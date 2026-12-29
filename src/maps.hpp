#pragma once
#include "climate.hpp"

namespace mars {
enum class Chart { natural,temperature,pressure,humidity,soil,water,dry };
constexpr const wchar_t* legends[]={
    L"Рельеф",L"Воздух   −100 … −40 °C", L"Давление   200 … 1 000 Па",
    L"Влажность   0 … 100 %", L"Вода в грунте   0 … 0,4 кг/м²",
    L"Лёд H₂O   0 … 1 000 м · лог.", L"Лёд CO₂   0 … 3 м · лог."
};
inline double humidity(const Column& c,const Mixture& air) {
    return air.partial(c.gas[Vapour],Vapour)/saturationPa(c.air);
}

struct Reading { float ice,dry,value,haze; };
struct Deposit { float water,dry; };

// A read-only publication for both renderers, replaced on the UI thread.
// Coordinates are cell-centred and continuous over the longitude seam.
struct ClimateMap {
    Chart chart=Chart::natural;
    unsigned revision=0;
    std::vector<Reading> pixels=std::vector<Reading>(cellCount);
    std::vector<Deposit> depth=std::vector<Deposit>(cellCount);
    void update(const Climate& state,Chart mode) {
        chart=mode;
        for(int i=0;i<cellCount;++i) {
            const auto& c=state.cells[i];
            const double water=c.ice/densityIce,dry=c.dry/densityCO2;
            double v=0;
            switch(chart) {
                case Chart::temperature: v=(c.air-173.15)/60.; break;
                case Chart::pressure: v=(Mixture(c.gas).pressure()-200.)/800.; break;
                case Chart::humidity: v=humidity(c,Mixture(c.gas)); break;
                case Chart::soil: v=c.bound/.4; break;
                case Chart::water: v=log1p(water*100000.)/log(100000001.); break;
                case Chart::dry: v=log1p(dry*1000.)/log(3001.);; break;
                default: break;
            }
            pixels[i]={float(c.iceCover()),float(c.dryCover()),float(saturate(v)),
                       float(1.-exp(-c.haze*80.))};
            depth[i]={float(water),float(dry)};
        }
        // Longitude cells get very narrow at high latitudes. Give the
        // displayed ice field a comparable footprint east-west and north-
        // south. Keep the actual mass, section depths and panel data intact.
        if(mode==Chart::natural || mode==Chart::water || mode==Chart::dry) {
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
    Deposit section(Vec p) const {
        const double lon=p.longitude(),lat=p.latitude();
        const int index=cellIndex(lon,lat);
        const int x=index%gridW,y=index/gridW;
        const double dx=lon*gridW/tau-x-.5,dy=(.25-lat/tau)*gridW-y-.5;
        constexpr double cellWidth=length/gridW;
        const double northSouth=(.5-fabs(dy))*cellWidth;
        const double eastWest=(.5-fabs(dx))*cellWidth*cos(lat);
        if(northSouth>=1. && eastWest>=1.) return depth[index];
        const int otherX=(x+(dx<0 ? gridW-1 : 1))%gridW;
        const int otherY=int(clamp(y+(dy<0 ? -1 : 1),0,gridH-1));
        auto blendDepth=[](Deposit a,Deposit b,double distance) {
            const float t=float(smooth(.5-.5*distance));
            return Deposit{a.water+(b.water-a.water)*t,a.dry+(b.dry-a.dry)*t};
        };
        auto row=[&](int j) {
            return blendDepth(depth[j*gridW+x],depth[j*gridW+otherX],eastWest);
        };
        return blendDepth(row(y),row(otherY),northSouth);
    }
    Reading sample(Vec p) const {
        double x=p.longitude()*gridW/tau-.5, y=(.25-p.latitude()/tau)*gridW-.5;
        int i=int(floor(x)),j=int(floor(y));
        auto get=[&](int a,int b) {
            return pixels[(b<0?0:b>=gridH?gridH-1:b)*gridW+(a+gridW)%gridW];
        };
        auto mixReading=[](Reading a,Reading b,float t) {
            return Reading{a.ice+t*(b.ice-a.ice),a.dry+t*(b.dry-a.dry),
                           a.value+t*(b.value-a.value),a.haze+t*(b.haze-a.haze)};
        };
        return mixReading(mixReading(get(i,j),get(i+1,j),float(x-i)),
                          mixReading(get(i,j+1),get(i+1,j+1),float(x-i)),float(y-j));
    }
};
inline ClimateMap fields;
inline Pixel legendColour(double t) {
    constexpr Pixel stops[]={0x122637,0x236377,0x609786,0xdab275,0xf5ebca};
    t=saturate(t)*4.;
    const int k=t>=4. ? 3 : int(t);
    return mix(stops[k],stops[k+1],t-k);
}
} // namespace mars
