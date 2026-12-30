#pragma once
#include "../ice/ice_heat.hpp"
#include <vector>

namespace mars::stats {
enum Field {
    Time,Ground,Coldest,Hottest,Air,Pressure,Albedo,IceArea,Mass,Water,Carbon,
    Distance,Flux,Sunlight,Shadow,Reflected,InAir,OnLand,Infrared,Net,Geo,
    Latent,Stored,Residual,Greenhouse,Escape,Cloud,Steam,Bound,Frozen,Buried,Caves,
    NorthIce,SouthIce,NorthDry,SouthDry,NorthArea,SouthArea,Ocean,Condense,Sublime,
    DryIn,DryOut,LostHeat,BodyHeat,Absorbed,LatentSol,EscapeRate,GasStart,LegacyFields=GasStart+3*gasCount,
    Liquid=LegacyFields,SurfaceLiquid,BedLiquid,CaveLiquid,CloudLiquid,GroundIce,GroundVapour,Fields
};
using Point=std::array<double,Fields>;

// The recent and annual windows are ring buffers. Older points thin out
// in pairs when needed, retaining the initial state and the whole time span.
template<int N> struct Series {
    std::vector<Point> values;
    uint32_t first=0;
    static constexpr int limit=N;
    const Point& at(size_t n) const { return values[(first+n)%N]; }
    const Point& last() const { return at(values.size()-1); }
    void add(const Point& p) {
        if(values.size()<N) values.push_back(p);
        else { values[first]=p; first=(first+1)%N; }
    }
    bool valid(double time) const {
        if(values.empty() || values.size()>N || first>=N || (values.size()<N && first)) return false;
        double prior=-1.;
        for(size_t j=0;j<values.size();++j) {
            const auto& p=at(j);
            for(double x:p) if(!std::isfinite(x)) return false;
            if(!(p[Time]>=0 && p[Time]>prior && p[Time]<=time && p[Mass]>0. &&
                 p[Ground]>=p[Coldest] && p[Ground]<=p[Hottest] && p[Pressure]>0.)) return false;
            prior=p[Time];
        }
        return true;
    }
};
struct Archive {
    Series<1024> recent;
    Series<680> annual;
    Series<512> longTerm;
    double spacing=solSeconds,origin=0.,integral=0.;
    bool valid(double time) const {
        return spacing>=solSeconds && std::isfinite(spacing+origin+integral) &&
            origin>0. && recent.valid(time) && annual.valid(time) && longTerm.valid(time);
    }
    void add(const Point& p) {
        recent.add(p);
        if(annual.values.empty() || floor(annual.last()[Time]/solSeconds)<floor(p[Time]/solSeconds))
            annual.add(p);
        if(longTerm.values.empty() || p[Time]>=longTerm.last()[Time]+spacing) {
            if(longTerm.values.size()==longTerm.limit) {
                auto& v=longTerm.values;
                for(size_t i=0;i<v.size()/2;++i) v[i]=v[2*i];
                v.resize(v.size()/2);
                spacing*=2.;
            }
            longTerm.add(p);
        }
    }
    template<class Plot> void visit(double now,int window,Plot plot) const {
        const double durations[]={solSeconds,10.*solSeconds,.25*year,year};
        const double from=window==4 ? 0. : now-durations[window];
        double last=-1.;
        auto send=[&](const auto& data,double stop) {
            for(size_t i=0;i<data.values.size();++i) {
                const Point& v=data.at(i);
                if(v[Time]>=from && v[Time]>last && v[Time]<stop) { plot(v); last=v[Time]; }
            }
        };
        if(window==4) send(longTerm,annual.at(0)[Time]);
        if(window>=2) send(annual,recent.at(0)[Time]);
        send(recent,now+1.);
    }
};
// Independent inventory, J/m². Reference phase is condensed. Include
// lifting work of the powered mixer relative to the local rock surface.
inline double energy(const Column& c,double* bodies=nullptr) {
    const double blocks=c.stones.energy(c.strata.exposure,c.composition);
    if(bodies) *bodies=blocks;
    double u=thermal::iceEnergy(c)+blocks+c.liquid*(water::cp*c.poolT+water::offset(0.));
    for(int j=0;j<layerCount;++j) {
        const auto& l=c.layers[j];
        u+=l.heat()+water::offset(0.)*l.drops+.5*(Mixture(l.gas).mass+l.cloud)*c.wind[j].squared();
    }
    u+=latentCO2*c.gas[CO2]+latentH2O*c.gas[Vapour]+c.bound*soil::waterCp*c.boundT;
    for(int j=0;j<soil::beds;++j) {
        const auto& b=c.strata.bed[j];
        u+=b.capacity()*c.meanBed(j)+latentH2O*b.vapour+water::offset(0.)*b.liquid;
        u-=gravity*b.mass()*(soil::face(soil::first[j])+.5*soil::width(j));
    }
    return u;
}
} // namespace mars::stats
