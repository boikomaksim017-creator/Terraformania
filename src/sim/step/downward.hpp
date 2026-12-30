#pragma once
#include "../atmosphere/radiation.hpp"
#include <cstdint>

namespace mars::down {
struct Constants {
    uint32_t columns;
    float sigma,padding[2];
};
inline Constants constants(unsigned n) { return {n,float(ir::sigma),{}}; }
struct Input {
    float dt,t[layerCount],cap[layerCount],absorb[layerCount*ir::bands];
};
struct Result {
    float beam[ir::bands],heating[layerCount];
};
static_assert(sizeof(Constants)==16 && sizeof(Input)==452 && sizeof(Result)==80);
inline void pack(const Column& c,const ir::Radiation& light,double dt,Input& v) {
    v.dt=float(dt);
    for(int j=0;j<layerCount;++j) {
        v.t[j]=float(c.layers[j].temperature);
        v.cap[j]=float(c.layers[j].capacity());
        for(int b=0;b<ir::bands;++b) v.absorb[j*ir::bands+b]=float(light.absorptance[j][b]);
    }
}
// The top boundary has no incoming IR. Trace the layer fluxes in double
// and close the surface budget from their sum, independently of the bands.
inline bool accept(const Column& c,double dt,const Result& r,ir::Radiation& light) {
    double flux=0.,spectrum=0.;
    constexpr double tolerance=.001; // W/m², as in the outgoing pass
    for(int j=layerCount-1;j>=0;--j) {
        const auto& l=c.layers[j];
        const double net=r.heating[j];
        if(!std::isfinite(net) || net < -ir::flux(l.temperature)-tolerance ||
           net>flux+tolerance || l.temperature+net*dt/l.capacity()<=0.) return false;
        flux-=net;
    }
    for(float f:r.beam) {
        if(!(f>=0. && std::isfinite(f))) return false;
        spectrum+=f;
    }
    if(flux<0. || fabs(flux-spectrum)>tolerance || (flux>0. && !spectrum)) return false;
    light.down=flux;
    for(int j=0;j<layerCount;++j) light.heating[j]=r.heating[j];
    for(int b=0;b<ir::bands;++b) light.beam[b]=spectrum ? flux*r.beam[b]/spectrum : 0.;
    return true;
}
} // namespace mars::down
