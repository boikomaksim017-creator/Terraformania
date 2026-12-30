#pragma once
#include "../sim/step/climate.hpp"
#include "../sim/atmosphere/sunlight.hpp"
#include "terrain.hpp"
#ifdef _MSC_VER
#include <execution>
#endif

namespace mars {
enum class Chart { natural,temperature,pressure,humidity,soil,water,dry,buried,clouds,balance,wind };
constexpr const wchar_t* legends[]={
    L"Рельеф",L"Воздух   −140 … +20 °C", L"Давление   0 … 1 200 Па",
    L"Влажность   0 … 100 %", L"Связанная вода   0 … 0,4 кг/м²",
    L"Лёд H₂O   0 … 4 000 м · лог.", L"Лёд CO₂   0 … 3 м · лог.",
    L"Подземный лёд   0 … 500 м · лог.",
    L"Облака · τ   0 … 10 · лог.", L"Рад. баланс   ±500 Вт/м²",
    L"Ветер   0 … 300 м/с · лог."
};
static_assert(std::size(legends)==int(Chart::wind)+1);

// Evaluate each published climate column at its centre, at simulation time
// (the camera can be interpolated ahead of that instant).
inline optics::Diagnostics radiationAt(const Climate& state,int i,const Sun& sun,const Sky& sky) {
    const auto p=grid()[i].normal;
    const double mu=fmax(0.,p.dot(sun.dir));
    return optics::diagnose(state.cells[i],state.illumination*sun.flux*mu*sky.transmission(p),mu);
}
// Display transforms only. Keep the signs and the zero crossing visible
// when heating in the air is much smaller than the flux at the ground.
constexpr double cloudMax=10.,balanceMax=500.;
inline double cloudScale(double depth) { return log1p(1000.*depth)/log1p(1000.*cloudMax); }
inline double balanceScale(double flux) { return .5+.5*asinh(flux/2.)/asinh(balanceMax/2.); }
inline double balanceFlux(double t) { return 2.*sinh((2.*t-1.)*asinh(balanceMax/2.)); }
// A logarithmic colour scale leaves room for weak winds. Neither this
// range nor the length of an arrow affects the measured velocity.
constexpr double windMax=300.,windReference=.1; // m/s
inline double windScale(double speed) { return log1p(speed/windReference)/log1p(windMax/windReference); }
inline double windSpeed(double t) { return windReference*expm1(t*log1p(windMax/windReference)); }
// Bearing TO which the air moves, clockwise from local north. Callers
// label calm separately because atan2(0,0) is not a physical bearing.
inline double windBearing(Wind v) { return positive(atan2(v.east,v.north))/deg; }
inline const wchar_t* windDirection(Wind v) {
    constexpr const wchar_t* points[]={L"С",L"СВ",L"В",L"ЮВ",L"Ю",L"ЮЗ",L"З",L"СЗ"};
    return v.speed()>0. ? points[int(windBearing(v)/45.+.5)%8] : L"Штиль";
}
inline Vec windVector(Vec p,Wind v) {
    const double lon=p.longitude();
    const Vec east{-sin(lon),cos(lon),0.};
    return east*v.east+cross(p,east)*v.north;
}
inline double humidity(const Column& c,const Mixture& air) {
    const auto& l=c.layers.front();
    return air.pressure()*sigmaGrid.mid[0]*Mixture(l.gas).fraction(l.gas[Vapour],Vapour)/saturationPa(l.temperature);
}

// Piecewise log scale: leave half the palette for structure within the caps.
inline double iceScale(double h) {
    return h<=.001 ? .25*log1p(h*100000.)/log(101.) :
           h<=10. ? .25+.25*log(h*1000.)/log(10000.) :
           .5+.5*log1p((h-10.)/600.)/log(7.65);
}
inline double iceMetres(double level) {
    return level<=.25 ? expm1(4.*level*log(101.))/100000. :
           level<=.5 ? .001*exp(4.*(level-.25)*log(10000.)) :
           10.+600.*expm1(2.*(level-.5)*log(7.65));
}
inline double buriedScale(double h) { return log1p(1000.*h)/log(500001.); }
struct Reading { float ice,dry,value,haze; };
struct Deposit { float water,dry; };

// A read-only publication for both renderers, replaced on the UI thread.
// Coordinates are cell-centred and continuous over the longitude seam.
struct ClimateMap {
    Chart chart=Chart::natural;
    int windLayer=0;
    bool globeReady=false;
    unsigned revision=0;
    std::vector<Reading> pixels=std::vector<Reading>(cellCount);
    std::vector<Deposit> depth=std::vector<Deposit>(cellCount);
    std::vector<Deposit> thick=std::vector<Deposit>(cellCount);
    std::vector<float> glacier=std::vector<float>(iceSize);
    SpaceHistory history;
    std::vector<CaveState> caves=std::vector<CaveState>(caveCount);
    unsigned trackId=~0u;
    void updateTrack() {
        selectImpacts(history);
        if(trackId==activeSection.revision) return;
        const Track track(activeSection.longitude);
        bool changed=false;
        for(int i=0;i<count;++i) {
            const auto p=track.at(i*step);
            const double shift=polarSample(glacier,p)-polarSample(atlas().polar,p);
            if(fabs(shift-activeSection.sheetLift[i])>.0001) {
                activeSection.sheetLift[i]=shift;
                changed=true;
            }
        }
        if(changed) ++activeSection.revision;
        trackId=activeSection.revision;
    }
    void update(const Climate& state,Chart mode,double seconds=0.,bool globe=true,int layer=0) {
        chart=mode;
        windLayer=layer;
        // A section only needs the diagnostic profiles it intersects.
        // Complete the globe on return, even if simulation time is paused.
        globeReady=globe || mode!=Chart::balance;
        const Sun sun(seconds);
        const Sky sky(sun);
        history=state.history;
        caves=state.caves;
        for(int i=0;i<iceSize;++i) {
            const float h=float(state.sheet.depth(i,state.cells));
            if(h!=glacier[i]) trackId=~0u;
            glacier[i]=h;
        }
        updateTrack();
        auto publish=[&](Reading& pixel) {
            const int i=int(&pixel-pixels.data());
            const auto& c=state.cells[i];
            const double water=c.ice/densityIce,dry=c.dry/densityCO2;
            const double cloud=optics::depth(c);
            double v=0;
            switch(chart) {
                case Chart::temperature: v=(surfaceAir(c,Mixture(c.gas))-133.15)/160.; break;
                case Chart::pressure: v=Mixture(c.gas).pressure()/1200.; break;
                case Chart::humidity: v=humidity(c,Mixture(c.gas)); break;
                case Chart::buried: v=buriedScale(c.strata.ice()/densityIce); break;
                case Chart::soil: v=c.bound/.4; break;
                case Chart::water: v=iceScale(water); break;
                case Chart::dry: v=log1p(dry*1000.)/log(3001.); break;
                case Chart::clouds: v=cloudScale(cloud); break;
                case Chart::balance: if(globe) v=balanceScale(radiationAt(state,i,sun,sky).net); break;
                case Chart::wind: v=windScale(c.wind[windLayer].speed()); break;
                default: break;
            }
            pixel={float(1.-exp(-c.ice/.032)),float(c.dryCover()),float(saturate(v)),
                   float(-expm1(-cloud))};
            depth[i]={float(water),float(dry)};
            // Keep only the shallow rim local. Broader seasonal deposits
            // must not form metre-high cliffs at the climate boundaries.
            thick[i]={float(fmax(0.,water-.06)),float(fmax(0.,dry-.06))};
        };
#ifdef _MSC_VER
        if(mode==Chart::balance && globe)
            std::for_each(std::execution::par,pixels.begin(),pixels.end(),publish);
        else
#endif
            std::for_each(pixels.begin(),pixels.end(),publish);
        // Longitude cells get very narrow at high latitudes. Give the
        // displayed ice field a comparable footprint east-west and north-
        // south. Keep the actual mass, section depths and panel data intact.
        if(mode==Chart::natural || mode==Chart::water || mode==Chart::dry || mode==Chart::buried) {
            for(int y=0;y<gridH;++y) {
                double width=sin((y+.5)*tau/gridW);
                if(width>=.5) continue;
                const double sigma=.55/width;
                int extent=int(ceil(3.*sigma));
                float kernel[gridW]{};
                double sum=0.;
                for(int d=0;d<=extent;++d) {
                    kernel[d]=float(exp(-.5*d*d/(sigma*sigma)));
                    sum+=kernel[d]*(d?2.:1.);
                }
                std::array<Reading,gridW> row{};
                const int rowOffset=y*gridW;
                for(int x=0;x<gridW;++x) {
                    double ice=0,dry=0,value=0;
                    for(int d=-extent;d<=extent;++d) {
                        auto v=pixels[rowOffset+(x+d+gridW)%gridW];
                        double weight=kernel[d<0?-d:d];
                        ice+=v.ice*weight; dry+=v.dry*weight; value+=v.value*weight;
                    }
                    row[x]={float(ice/sum),float(dry/sum),float(value/sum),pixels[rowOffset+x].haze};
                }
                for(int x=0;x<gridW;++x) pixels[rowOffset+x]=row[x];
            }
        }
        ++revision;
    }
    // At ground scale, feather the cell boundary over one metre on each
    // side. This is a display footprint, not transport between reservoirs.
    // Use world distances so the margin does not follow the camera or zoom.
    Deposit frost(Vec p) const {
        const double lon=p.longitude(),lat=p.latitude();
        const int index=cellIndex(lon,lat);
        const int x=index%gridW,y=index/gridW;
        const double dx=lon*gridW/tau-x-.5,dy=(.25-lat/tau)*gridW-y-.5;
        constexpr double cellWidth=length/gridW;
        const double northSouth=(.5-fabs(dy))*cellWidth;
        const double eastWest=(.5-fabs(dx))*cellWidth*cos(lat);
        const int otherX=(x+(dx<0 ? gridW-1 : 1))%gridW;
        const int otherY=int(clamp(y+(dy<0 ? -1 : 1),0,gridH-1));
        auto blendDepth=[](Deposit a,Deposit b,double weight) {
            const float t=float(weight);
            return Deposit{a.water+(b.water-a.water)*t,a.dry+(b.dry-a.dry)*t};
        };
        auto thin=[&](int i) {
            return Deposit{depth[i].water-thick[i].water,depth[i].dry-thick[i].dry};
        };
        auto row=[&](int j) {
            const int a=j*gridW+x,b=j*gridW+otherX;
            auto edge=blendDepth(thin(a),thin(b),smooth(.5-.5*eastWest));
            auto cap=blendDepth(thick[a],thick[b],fabs(dx));
            return std::array<Deposit,2>{edge,cap};
        };
        const auto a=row(y),b=row(otherY);
        auto edge=blendDepth(a[0],b[0],smooth(.5-.5*northSouth));
        auto cap=blendDepth(a[1],b[1],fabs(dy));
        return {edge.water+cap.water,edge.dry+cap.dry};
    }
    Deposit section(Vec p) const {
        auto dep=frost(p);
        dep.water+=float(polarSample(glacier,p));
        return dep;
    }
    Reading sample(Vec p) const { // seasonal field plus the local perennial sheet
        double x=p.longitude()*gridW/tau-.5, y=(.25-p.latitude()/tau)*gridW-.5;
        int i=int(floor(x)),j=int(floor(y));
        auto get=[&](int a,int b) {
            return pixels[(b<0?0:b>=gridH?gridH-1:b)*gridW+(a+gridW)%gridW];
        };
        auto mixReading=[](Reading a,Reading b,float t) {
            return Reading{a.ice+t*(b.ice-a.ice),a.dry+t*(b.dry-a.dry),
                           a.value+t*(b.value-a.value),a.haze+t*(b.haze-a.haze)};
        };
        Reading c=mixReading(mixReading(get(i,j),get(i+1,j),float(x-i)),
                          mixReading(get(i,j+1),get(i+1,j+1),float(x-i)),float(y-j));
        const double h=polarSample(glacier,p);
        if(h>0.) {
            c.ice+=float((1.-c.ice)*smooth(h/.05));
            if(chart==Chart::water)
                c.value=float(saturate(iceScale(h+iceMetres(c.value))));
        }
        return c;
    }
};
inline ClimateMap fields;
inline Pixel legendColour(double t,bool balance=false) {
    constexpr Pixel sequential[]={0x122637,0x236377,0x609786,0xdab275,0xf5ebca};
    constexpr Pixel diverging[]={0x97e4ff,0x367db2,0x242631,0xc86442,0xffdfa0};
    const auto* stops=balance?diverging:sequential;
    t=saturate(t)*4.;
    const int k=t>=4. ? 3 : int(t);
    return mix(stops[k],stops[k+1],t-k);
}
} // namespace mars
