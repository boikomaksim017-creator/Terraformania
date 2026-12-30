#pragma once
#include "cave_geometry.hpp"

namespace mars::cave {
// The original 25 cm of boundary rock, resolved normal to the surface.
// Cell centres at 2.5, 10 and 20 cm. Units and assumptions: data/CAVES.md.
constexpr double skinDepth=.25;
constexpr double skinCapacity=540000.; // J/(m² K), total over all three cells
struct Skin {
    double t=210.,ice=0.; // exposed rock (K), frost (kg)
    double middle=210.,inner=210.,liquid=0.;
    void uniform(double temperature) { t=middle=inner=temperature; }
    bool valid() const {
        return t>0. && t<2000. && middle>0. && middle<2000. && inner>0. && inner<2000. &&
               ice>=0. && liquid>=0. && std::isfinite(ice+liquid);
    }
};
inline double capacity(const Skin& s,const SurfacePart& p) {
    return p.area*(.2*skinCapacity)+s.ice*soil::waterCp+s.liquid*water::cp;
}
inline double energy(const Skin& s,const SurfacePart& p) {
    return capacity(s,p)*s.t+s.liquid*water::offset(0.)+p.area*(.4*skinCapacity)*(s.middle+s.inner);
}

// Backward Euler. Eliminate the two deeper cells and the finite regional
// contact first. The same flux goes into the regional nodes on recovery.
inline double conduct(Skin& s,const SurfacePart& p,Column& c,const soil::Medium& medium,
                      double area,double input,double sky,double dt) {
    const soil::Contact contact(p.depth);
    const double rock=contact.temperature(c.subsurface);
    const double ka=medium.conductivity[soil::layer(p.depth)]*p.area;
    const double back=ka/(.05+dt*ka*contact.inverseCapacity(medium.heat)/area);
    const double storage=.4*skinCapacity*p.area/dt;
    const double k12=ka/.10,k01=ka/.075;
    const double inv2=1./(storage+k12+back);
    const double b2=(storage*s.inner+back*rock)*inv2;
    const double inv1=1./(storage+k01+k12*(storage+back)*inv2);
    const double b1=(storage*s.middle+k12*b2)*inv1;
    const double front=capacity(s,p)/dt;
    const double slope=front+k01*(storage+k12*(storage+back)*inv2)*inv1;
    const double rhs=front*s.t+k01*b1+input;
    const double coeff=sky*ir::emissivity*ir::sigma;
    double t=s.t;
    for(int it=0;it<10;++it) {
        const double b=coeff*t*t*t;
        const double change=((slope+b)*t-rhs)/(slope+4.*b);
        t-=change;
        if(fabs(change)<1.e-9) break;
    }
    s.t=t;
    s.middle=b1+k01*inv1*t;
    s.inner=b2+k12*inv2*s.middle;
    contact.add(c.subsurface,dt*back*(s.inner-rock)/area,medium.heat);
    return sky*ir::emissivity*ir::flux(t);
}

// Optional laboratory load. One square metre is partitioned from the
// existing wall, including the thermal history, frost and share of light.
// The plate and its finite electrical supply are part of the initial state.
struct Experiment {
    static constexpr double area=1.;
    static constexpr thermal::Body plate{{7800.,480.,36.,.2,.9},{.005,.5,1.,.25,.01}};
    uint32_t installed=0;
    Skin patch;
    thermal::State body;
    double watts=0.,remaining=0.,spent=0.; // W, J, J
    bool valid(const SurfacePart& wall) const {
        return installed<=1 && patch.valid() && body.valid() && watts>=0. && remaining>=0. &&
               spent>=0. && std::isfinite(watts+remaining+spent+plate.energy(body)) &&
               (installed ? wall.area>area : patch.ice==0. && patch.liquid==0. && watts==0. && remaining==0. && spent==0.);
    }
    double interval(double dt) const {
        if(!installed) return dt;
        // Resolve heating and cooldown even inside seasonal steps.
        dt=std::min(dt,60.);
        if(watts>0. && remaining>0.) {
            const double stop=remaining/watts;
            if(dt-stop<dt) dt=std::min(dt,stop);
        }
        return dt;
    }
    void advance(soil::Reservoir gas,soil::Reservoir opposite,double h,double k,double dt) {
        const double q=watts>0. && dt>=remaining/watts ? remaining : std::min(remaining,watts*dt);
        remaining-=q;
        spent+=q;
        const double contact=1./(plate.resistance()+.025/k);
        plate.advance(body,1.,{patch.t,capacity(patch,{area})},gas,contact,h,0.,0.,dt,0.,q);
        const double a=body.skin,b=opposite.t;
        const double radiation=plate.material.emissivity*plate.shape.exposed*ir::sigma*(a+b)*(a*a+b*b);
        plate.skin(body).exchange(opposite,radiation,dt);
    }
};
} // namespace mars::cave
