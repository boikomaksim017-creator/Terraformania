#pragma once
#include "../planet/grid.hpp"

namespace mars::wind {
// Rotate in the local east/north basis. Positive angle turns north
// towards east. There is no work in either Coriolis or basis rotation.
inline Wind rotate(Wind v,double cosine,double sine) {
    return {cosine*v.east+sine*v.north,cosine*v.north-sine*v.east};
}
inline Wind coriolis(Wind v,double sinLatitude,double seconds) {
    const double angle=2.*(tau/sidereal)*sinLatitude*seconds;
    return rotate(v,cos(angle),sin(angle));
}
inline double mass(const Stratum& l) { return Mixture(l.gas).mass+l.cloud; }
inline double kinetic(const Column& c) {
    double sum=0.;
    for(int j=0;j<layerCount;++j) sum+=.5*mass(c.layers[j])*c.wind[j].squared();
    return sum;
}
// A change of column mass through the stationary substrate, a cave
// or a phase boundary transfers momentum to/from the stationary body.
using Masses=std::array<double,layerCount>;
inline Masses masses(const Column& c) {
    Masses m{};
    for(int j=0;j<layerCount;++j) m[j]=mass(c.layers[j]);
    return m;
}
inline void couple(Column& c,const Masses& before) {
    double deposited=0.;
    for(int j=0;j<layerCount;++j) {
        auto& l=c.layers[j];
        const double after=mass(l);
        if(before[j]==after) continue;
        auto& v=c.wind[j];
        const double old=before[j]*v.squared();
        if(after==0.) {
            deposited+=.5*old;
            v={};
            continue;
        }
        if(after>before[j]) {
            v.east*=before[j]/after;
            v.north*=before[j]/after;
        }
        l.temperature+=.5*(old-after*v.squared())/l.capacity();
    }
    if(deposited>0.) for(auto& l:c.layers) if(l.capacity()>0.) {
        l.temperature+=deposited/l.capacity();
        break;
    }
}
// Transport across adjoining pressure columns, returning the change
// in gravitational potential energy in joules. Horizontal fluxes are
// independent of any frame, graphics device, save or calendar request.
double advance(std::vector<Column>& cells,const std::vector<Site>& sites,double dt);
} // namespace mars::wind
