#pragma once
#include "wall.hpp"

namespace mars::cave {
// All masses in an underground control volume are kg, not kg/m².
// Use the same sensible enthalpy reference as the external column.
struct Parcel {
    Inventory gas{};
    double t=210.;
    double heat() const { return Mixture(gas).capacity*t; }
    double pressure(double volume) const { return gasConstant*Mixture(gas).moles*t/volume; }
};
struct Zone {
    thermal::Bank stones;
    Parcel air;
    std::array<Skin,faces> skin{};
    Experiment test;
    bool install(const Chamber& g,double watts,double joules) {
        auto& wall=skin[Wall];
        const auto& p=g.part[Wall];
        if(test.installed || !(p.area>Experiment::area && watts>=0. && joules>=0. &&
           std::isfinite(watts+joules))) return false;
        test.installed=1;
        test.watts=watts;
        test.remaining=joules;
        test.body={wall.t,wall.t};
        test.patch=wall;
        test.patch.ice*=Experiment::area/p.area;
        wall.ice-=test.patch.ice;
        test.patch.liquid*=Experiment::area/p.area;
        wall.liquid-=test.patch.liquid;
        return true;
    }
    SurfacePart part(const Chamber& g,int face) const {
        auto p=g.part[face==faces ? Wall : face];
        if(test.installed && (face==Wall || face==faces)) {
            const double a=face==Wall ? p.area-Experiment::area : Experiment::area;
            p.sky*=a/p.area;
            p.area=a;
        }
        return p;
    }
    Skin& surface(int f) { return f==faces ? test.patch : skin[f]; }
    Skin average(const Chamber& g,int f) const {
        auto mean=skin[f];
        if(test.installed && f==Wall) {
            const double weight=Experiment::area/g.part[f].area;
            mean.ice+=test.patch.ice; mean.liquid+=test.patch.liquid;
            mean.t+=weight*(test.patch.t-mean.t);
            mean.middle+=weight*(test.patch.middle-mean.middle);
            mean.inner+=weight*(test.patch.inner-mean.inner);
        }
        return mean;
    }
    double rockHeat(const Chamber& g) const {
        double total=0.;
        for(int f=0;f<faces;++f) total+=energy(skin[f],part(g,f));
        if(test.installed) total+=energy(test.patch,part(g,faces));
        return total;
    }
    double ice() const { return skin[0].ice+skin[1].ice+skin[2].ice+test.patch.ice; }
    double liquid() const { return skin[0].liquid+skin[1].liquid+skin[2].liquid+test.patch.liquid; }
    double space(const Chamber& g) const { return g.volume-ice()/densityIce-liquid()/water::rho; }
    double pressure(const Chamber& g) const { return air.pressure(space(g)); }
    double humidity(const Chamber& g) const {
        return air.gas[Vapour]*gasConstant*air.t/(space(g)*gases[Vapour].molar*saturationPa(air.t));
    }
};
struct Flow {
    double net=0.,both=0.; // signed net kg/s and one branch of countercurrent flow
    bool valid() const { return std::isfinite(net) && std::isfinite(both) && both>=0.; }
};
struct Ports {
    double shaft=1.,cracks=1.; // fractions of open area for isolation experiments
};
inline double sitePressure(const Column& c,double dz) {
    const Mixture mix(c.gas);
    return mix.pressure()*exp(-gravity*dz*mix.molar()/(gasConstant*c.air));
}

struct Outside {
    Parcel air;
    double area,p;
    Wind velocity;
    Outside(const Column& c,const Site& cell,double height)
        :area(cell.area),p(sitePressure(c,height-cell.elevation)),velocity(c.wind.front()) {
        const auto& base=c.layers.front();
        air.t=base.temperature;
        for(int k=0;k<gasCount;++k) air.gas[k]=base.gas[k]*area;
    }
    void commit(Column& c) const {
        auto& base=c.layers.front();
        for(int k=0;k<gasCount;++k) base.gas[k]=air.gas[k]/area;
        base.temperature+=(air.t-base.temperature)*Mixture(base.gas).capacity/base.capacity();
        c.collectAir();
    }
    double volume() const { return gasConstant*Mixture(air.gas).moles*air.t/p; }
};

// Exact exchange of donor enthalpies. A ventilation circuit can turn over
// the same gas many times in one climate step, including in a sealed pair.
inline void carry(Parcel& a,Parcel& b,const Mixture& ma,const Mixture& mb,double ab,double ba) {
    const double fa=ab/ma.mass,fb=ba/mb.mass;
    for(int k=0;k<gasCount;++k) {
        const double delta=fb*b.gas[k]-fa*a.gas[k];
        a.gas[k]+=delta;
        b.gas[k]-=delta;
    }
    const double ca=fa*ma.capacity,cb=fb*mb.capacity;
    const double diff=b.t-a.t;
    a.t+=cb*diff/(ma.capacity-ca+cb);
    b.t-=ca*diff/(mb.capacity-cb+ca);
}

// Exterior velocity in a port's own frame (m/s). Positive normal
// velocity points into the cave. Only shear stirs both ways.
struct Draft {
    double normal=0.,tangent=0.;
};
inline Flow connect(Parcel& a,double va,double za,Parcel& b,double vb,double zb,
                    Passage link,double dt,Draft draft={},bool shaft=false,bool driftOnly=false) {
    if(link.area<=0.) return {};
    const Mixture ma(a.gas),mb(b.gas);
    const double ra=ma.mass/va,rb=mb.mass/vb;
    const double pa=gasConstant*ma.moles*a.t/va,pb=gasConstant*mb.moles*b.t/vb;
    // Pressure at one elevation, plus the signed dynamic head (Pa).
    // The local pressure gradient already drove the outside wind.
    const double headWind=.5*ra*draft.normal*fabs(draft.normal);
    const double dp=pa-pb+gravity*((link.level-za)*ra-(link.level-zb)*rb)+headWind;
    const double head=fabs(dp),rho=dp>0.?ra:rb;
    const double mass=dp>0.?ma.mass:mb.mass;
    const double response=(dp>0.?pa:pb)/mass*(1.+(dp>0.?va/vb:vb/va));
    // Backward orifice law: m² = 2 rho (Cd A dt)² (|dp| - m dP/dm).
    // The donor itself is a finite reservoir. Use the implicit depletion
    // of the mobile fraction if a large external head persists.
    const double k=.62*link.area*dt;
    const double delta=response-head/mass;
    const double impulse=2.*head/(response+head/mass+sqrt(delta*delta+2.*head/(rho*k*k)));
    const double net=copysign(impulse,dp);
    if(driftOnly) {
        carry(a,b,ma,mb,std::max(0.,net),std::max(0.,-net));
        return {net/dt,0.};
    }
    // Opposite streams under a density contrast. In a vertical shaft
    // dense gas underneath lighter gas is stably stratified.
    const double buoyant=shaft?std::max(0.,ra-rb):fabs(ra-rb);
    const double convection=.16*sqrt(gravity*link.height*buoyant*(ra+rb)*.5);
    const double stirring=.035*fabs(draft.tangent)*ra;
    const double inverse=1./ma.mass+1./mb.mass;
    const double exchanged=-expm1(-link.area*(2.*dt)*(convection+stirring)*inverse)/inverse;
    // Remaining parcels after the signed displacement. Keep incoming
    // and outgoing mixtures simultaneous on each edge.
    const double crossflow=exchanged*(1.-fabs(net)/mass);
    carry(a,b,ma,mb,crossflow+std::max(0.,net),crossflow+std::max(0.,-net));
    return {net/dt,crossflow/dt};
}
} // namespace mars::cave
