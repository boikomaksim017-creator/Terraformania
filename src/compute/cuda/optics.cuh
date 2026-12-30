#pragma once
#include "../../sim/step/spectral.hpp"

namespace mars::spectral {
struct Axis { int index; double weight; };
inline double unit(double x) { return x<0. ? 0. : x>1. ? 1. : x; }
inline Axis interval(const double* axis,double value) {
    int i=0;
    while(i<4 && value>axis[i+1]) ++i;
    return {i,unit((value-axis[i])/(axis[i+1]-axis[i]))};
}

inline double interpolate(const Tables& tab,int row,int band,double f) {
    return (1.-f)*tab.tau[row][band]+f*tab.tau[row+1][band];
}

// One CUDA thread processes an entire column. Interpolate in log mass,
// pressure and temperature once per species, then distribute by layer.
// Each line sees the full absorber path, as in ir::absorption.
inline void absorption(const Input& v,const Trace* extra,const Tables& tab,down::Input& out) {
    auto gas=[&](int layer,int id) -> double {
        if(id<6) return v.gas[layer][id];
        return extra ? extra->gas[layer][id-6] : 0.;
    };
    out.dt=v.dt;
    // Accumulate in the destination so each thread needs just one slab array.
    for(float& a:out.absorb) a=0.f;
    for(int i=0;i<8;++i) {
        const int id=tab.line[i];
        if(!extra && id>=6) continue;
        double mass=0.,temperature=0.,pressure=0.;
        for(int j=0;j<8;++j) {
            const double m=gas(j,id);
            mass+=m;
            temperature+=m*v.t[j];
            pressure+=m*tab.mid[j];
        }
        if(!mass) continue;
        const double inv=1./mass;
        const Axis t=interval(tab.temps,temperature*inv);
        const Axis p=interval(tab.pressures,pressure*inv*v.pressure);
        const double path=tab.diffusivity*mass;
        const double bin=2.*(log2(path)+36.);
        constexpr int bins=Tables::bins;
        const int index=int(bin<0. ? 0. : bin>bins-2 ? bins-2 : bin);
        const double f=unit(bin-index);
        const double scale=bin<0. ? path*0x1p36 : bin>bins-1 ? path*0x1p-20 : 1.;
        const int r=((i*6+t.index)*6+p.index)*bins+index;
        for(int b=0;b<12;++b) {
            const double lo=(1.-p.weight)*interpolate(tab,r,b,f)
                           +p.weight*interpolate(tab,r+bins,b,f);
            const double hi=(1.-p.weight)*interpolate(tab,r+6*bins,b,f)
                           +p.weight*interpolate(tab,r+7*bins,b,f);
            const double line=scale*((1.-t.weight)*lo+t.weight*hi)*inv;
            for(int j=0;j<8;++j) out.absorb[j*12+b]+=float(gas(j,id)*line);
        }
    }

    // Collision paths contain N_A² and tiny cross sections in m⁵/molecule².
    // Keep both in FP64 up to their product. Only dimensionless local depths
    // and the frozen absorptances shared with the upward pass use FP32.
    const double factor=tab.diffusivity*tab.avogadro*tab.avogadro*v.pressure/tab.gasLaw;
    for(int j=0;j<8;++j) {
        out.t[j]=v.t[j];
        out.cap[j]=v.cap[j];
        const Axis t=interval(tab.temps,v.t[j]);
        double moles=0.;
        for(int i=0;i<11;++i) moles+=gas(j,i)*tab.inverseMolar[i];
        const double density=moles ? factor*tab.mid[j]/(v.t[j]*moles) : 0.;
        for(int i=0;i<6;++i) {
            const int x=tab.pairs[i][0],y=tab.pairs[i][1];
            if(!gas(j,x) || !gas(j,y)) continue;
            const double path=density*(gas(j,x)*tab.inverseMolar[x])*(gas(j,y)*tab.inverseMolar[y]);
            for(int b=0;b<12;++b) {
                const double cia=(1.-t.weight)*tab.cia[i][t.index][b]+t.weight*tab.cia[i][t.index+1][b];
                out.absorb[j*12+b]+=float(path*cia);
            }
        }
        for(int b=0;b<12;++b) {
            float& a=out.absorb[j*12+b];
            a=-expm1f(-a);
        }
    }
}
} // namespace mars::spectral
