#pragma once
#include "../atmosphere/air.hpp"

namespace mars::thermal {
// Eliminate each finite volume up to the surface. Resistance form remains
// regular when the last thin film sublimes. The regional equivalent water
// thickness represents both free frost and the radar sheet, counted once.
struct IceStep {
    struct Link { double offset,slope; };
    std::array<Link,18> links;
    double source,load;
    int count=0;
    template<int N> void add(const Layer<N>& layer,double h,double cv,double conductivity,double dt,
                             const float* pivots) {
        if(h<=0.) return;
        double bottom=h;
        for(int j=N-1;j>=0;--j) {
            const double top=Layer<N>::edge(j,h),dz=bottom-top;
            const double storage=cv*dz/dt;
            const double r=dz/conductivity;
            const double scale=soil::reciprocal(1.+r*(storage+load),pivots,count);
            source=(source+storage*layer.t[j])*scale;
            load=(storage+load)*scale;
            links[count++]={r*source,scale};
            bottom=top;
        }
    }
    IceStep(const Column& c,const soil::Step& ground,double dt,bool separate=false,
            const float* pivots=nullptr):source(ground.source),load(ground.load) {
        if(!separate) add(c.frost.water,c.waterDepth(),densityIce*soil::waterCp,2.4,dt,pivots);
        add(c.frost.co2,c.dry/densityCO2,densityCO2*gases[CO2].cp,.56,dt,pivots);
    }
    double finish(Column& c,double surface) const {
        int n=count;
        auto fill=[&](auto& layer) {
            for(auto& t:layer.t) {
                const auto& a=links[--n];
                t=surface=a.offset+a.slope*surface;
            }
        };
        if(c.dry>0.) fill(c.frost.co2);
        if(n && c.waterDepth()>0.) fill(c.frost.water);
        return surface;
    }
};
inline double baseT(const Column& c) {
    return c.waterDepth()>0. ? c.frost.water.t.back() :
        c.dry>0. ? c.frost.co2.t.back() : c.ground;
}
template<int N> inline void seed(Layer<N>& layer,double h,double top,double k) {
    for(int j=0;j<N;++j) layer.t[j]=top+soil::geothermal*Layer<N>::edge(j+1,h)/k;
}
inline void initIce(Column& c) {
    seed(c.frost.co2,c.dry/densityCO2,c.ground,.56);
    seed(c.frost.water,c.waterDepth(),c.core,2.4);
    c.glacierT=c.frost.water.t[0];
}
template<int N> inline double sample(const Layer<N>& layer,double top,double h,double d,bool flow,double k) {
    if(!(h>0.)) return NAN;
    double last=0.;
    for(int i=0;i<N;++i) {
        const double z=Layer<N>::edge(i+1,h);
        if(d<=z || i==N-1)
            return flow ? k*(top-layer.t[i])/(z-last) : top+(layer.t[i]-top)*((d-last)/(z-last));
        last=z; top=layer.t[i];
    }
    return NAN;
}
inline double iceAt(const Column& c,double d,double dry,double water,bool flow=false) {
    if(d<dry) return sample(c.frost.co2,c.ground,dry,d,flow,.56);
    return sample(c.frost.water,dry>0.?c.frost.co2.t.back():(c.sheetMass()>0.?c.glacierT:c.ground),water,d-dry,flow,2.4);
}
inline double iceEnergy(const Column& c) {
    return c.dry*gases[CO2].cp*c.frost.co2.mean(c.dry/densityCO2)+
           (c.ice+c.sheetMass())*soil::waterCp*c.frost.water.mean(c.waterDepth());
}
} // namespace mars::thermal
