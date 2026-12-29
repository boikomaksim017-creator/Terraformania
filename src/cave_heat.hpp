#pragma once
#include "cave_air.hpp"

namespace mars {
// Each climate worker owns its column and all the connected interiors.
inline const std::vector<std::vector<int>>& caveCells() {
    static const auto table=[] {
        std::vector<std::vector<int>> byCell(cellCount);
        for(int i=0;i<caveCount;++i) {
            const Vec p=caverns()[i].site;
            byCell[cellIndex(p.longitude(),p.latitude())].push_back(i);
        }
        return byCell;
    }();
    return table;
}
inline const std::vector<int>& caveColumns() {
    static const auto list=[] {
        std::vector<int> result;
        for(int i=0;i<cellCount;++i) if(!caveCells()[i].empty()) result.push_back(i);
        return result;
    }();
    return list;
}
namespace cave {
struct LightBudget {
    Fractions watts{}; // direct absorbed, per patch
    double power=0.;
    LightBudget()=default;
    LightBudget(const Plan& g,const Cavern& c,const Sun& sun,const Sky& sky,double absorption) {
        g.beam(watts,c,sun.dir,sky.transmission(c.site));
        for(auto& q:watts) { q*=sun.flux*absorption*g.mouth; power+=q; }
    }
};

// Energy in a 25 cm skin surrounding a chamber. The adjoining bed
// determines the conductance, the skin holds its own sensible energy.
constexpr double skinDepth=.25;
constexpr double skinCapacity=540000.; // J/(m² K)
inline double capacity(const Skin& s,const SurfacePart& p) {
    return p.area*skinCapacity+s.ice*soil::waterCp;
}
inline double radiativeK(double a,double b) {
    return ir::emissivity*ir::sigma*(a+b)*(a*a+b*b);
}

// Conservatively couple gas to water in the rock pores. The incoming
// vapour carries the donor's sensible heat. Phase change in the bed is
// handled by soil::diffuse on the same step.
inline void seep(Zone& zone,const Chamber& g,Column& c,const SurfacePart& part,double area,double dt) {
    const int j=soil::layer(part.depth);
    auto& bed=c.strata.bed[j];
    const double empty=bed.empty(soil::width(j));
    if(empty<=0.) return;
    auto& air=zone.air;
    const double v=zone.space(g);
    const double permeability=empty/soil::width(j);
    const double diffusion=.0003*610./zone.pressure(g)*permeability*permeability/.16;
    const double k=diffusion*dt*part.area/skinDepth;
    const double q=k*(bed.vapour/empty-air.gas[Vapour]/v)/(1.+k*(1./v+1./(empty*area)));
    const double mass=clamp(q,-air.gas[Vapour],bed.vapour*area);
    const double t=c.meanBed(j);
    bed.vapour=std::max(0.,bed.vapour-mass/area);
    air.gas[Vapour]+=mass;
    if(mass>0.) air.t+=(t-air.t)*soil::waterCp*mass/Mixture(air.gas).capacity;
    if(mass<0.) {
        const double d=(air.t-t)*soil::waterCp*(-mass/area)/bed.capacity();
        for(int i=soil::first[j];i<soil::first[j+1];++i) c.node(i)+=d;
    }
}

// Implicit mass transfer coefficient, kg per concentration difference.
// Saturation is evaluated at the new surface temperature. Both ice and
// vapour are finite. The latent term is applied once at the interface.
inline void frost(Zone& z,const Chamber& g,int face,double speed,double dt) {
    auto& s=z.skin[face];
    auto& gas=z.air;
    const auto& p=g.part[face];
    const double volume=z.space(g),cap=capacity(s,p);
    const double k=speed*p.area*dt,exchange=k/(volume+k);
    auto temperature=[&](double q) {
        const double added=std::max(0.,q)*soil::waterCp;
        return s.t+(q*latentH2O+added*(gas.t-s.t))/(cap+added);
    };
    auto target=[&](double q) {
        const double t=temperature(q);
        const double sat=saturationPa(t)*gases[Vapour].molar/(gasConstant*t);
        return exchange*(gas.gas[Vapour]-sat*volume);
    };
    double mass=clamp(target(0.),-s.ice,std::min(gas.gas[Vapour],volume*densityIce));
    if(mass==0.) return;
    if((mass>0. && target(mass)<mass) || (mass<0. && target(mass)>mass)) {
        double a=std::min(0.,mass),b=std::max(0.,mass);
        for(int it=0;it<20;++it) {
            const double trial=.5*(a+b);
            if(target(trial)>trial) a=trial; else b=trial;
        }
        mass=.5*(a+b);
    }
    s.t=temperature(mass);
    gas.gas[Vapour]-=mass;
    s.ice+=mass;
    if(mass<0.) gas.t+=(s.t-gas.t)*(-mass*soil::waterCp)/Mixture(gas.gas).capacity;
}
} // namespace cave

struct CaveState {
    std::array<cave::Zone,cave::rooms> zone{};
    // Signed flow: exterior -> central hall, then hall -> galleries.
    cave::Flow entry;
    std::array<cave::Flow,2> duct{},leak{};
    cave::Fractions light{};
    double wind=0.,outside=0.,outsideT=0.;
    double ice() const { return zone[0].ice()+zone[1].ice()+zone[2].ice(); }
    double meanWall(const cave::Plan& plan) const {
        double q=0.;
        for(int j=0;j<cave::rooms;++j) for(int f=0;f<cave::faces;++f)
            q+=zone[j].skin[f].t*plan.room[j].part[f].area;
        return q/plan.area;
    }
    bool valid(const cave::Plan& plan) const {
        if(!(wind>=0. && std::isfinite(wind) && outside>0. && std::isfinite(outside) &&
             outsideT>0. && outsideT<2000.) || !entry.valid()) return false;
        for(int i=0;i<2;++i) if(!duct[i].valid() || !leak[i].valid()) return false;
        for(double q:light) if(!(q>=0. && std::isfinite(q))) return false;
        for(int j=0;j<cave::rooms;++j) {
            const auto& z=zone[j];
            if(!z.stones.valid() || !(z.air.t>0. && z.air.t<2000. && z.space(plan.room[j])>0.)) return false;
            const auto p=z.pressure(plan.room[j]);
            if(!(p>0. && std::isfinite(p))) return false;
            for(double m:z.air.gas) if(!(m>=0. && std::isfinite(m))) return false;
            for(auto& s:z.skin) if(!(s.t>0. && s.t<2000. && s.ice>=0.)) return false;
        }
        return true;
    }
    void fill(const cave::Plan& plan,Column& c,const Site& site,double oldT=0.,double oldIce=0.) {
        auto& slab=c.layers.front();
        const Mixture low(slab.gas);
        outside=cave::sitePressure(c,plan.elevation-site.elevation);
        outsideT=slab.temperature;
        double used=0.;
        for(int j=0;j<cave::rooms;++j) {
            auto& z=zone[j];
            const auto& r=plan.room[j];
            for(int f=0;f<cave::faces;++f) {
                auto& s=z.skin[f];
                const auto& p=r.part[f];
                s.t=oldT>0. ? oldT : soil::Contact(p.depth).temperature(c.subsurface);
                s.ice=oldIce*p.area/plan.area;
            }
            z.stones.seed(z.skin[cave::Floor].t);
            const double scale=gasConstant*outsideT/low.molar();
            const double mass=outside*exp(gravity*r.centre/scale)*z.space(r)/scale;
            used+=mass;
            z.air.t=outsideT;
            for(int k=0;k<gasCount;++k) z.air.gas[k]=mass*slab.gas[k]/low.mass;
        }
        const double taken=used/(site.area*low.mass);
        for(auto& v:slab.gas) v*=1.-taken;
        c.collectAir();
    }

    void ventilate(const cave::Plan& plan,cave::Outside& env,double dt,cave::Ports ports={},bool driftOnly=false) {
        using namespace cave;
        wind=env.wind; outside=env.p; outsideT=env.air.t;
        auto& mid=zone[1]; const auto& hub=plan.room[1];
        const double radiusM=sqrt(plan.mouth/(.5*tau));
        // A final pressure sweep after heating accounts for expansion
        // and contraction without mixing a second time.
        constexpr int passes=5;
        auto record=[&](Flow& out,Flow f) {
            if(!driftOnly) out={.5*f.net,.5*f.both};
            else out.net+=.5*f.net/passes;
        };
        dt*=driftOnly ? .5/passes : .5;
        for(int pass=0;pass<(driftOnly?passes:1);++pass) {
            record(entry,connect(env.air,env.volume(),0.,mid.air,mid.space(hub),hub.centre,
                          {plan.mouth*ports.shaft,0.,2.*radiusM},dt,wind,true,driftOnly));
            for(int side=0;side<2;++side) {
                const int j=2*side;
                auto& gallery=zone[j]; const auto& r=plan.room[j];
                record(duct[side],connect(mid.air,mid.space(hub),hub.centre,gallery.air,gallery.space(r),
                                   r.centre,plan.passage[side],dt,0.,false,driftOnly));
                const auto& roof=r.part[Ceiling];
                const double gap=2.e-6*roof.area*ports.cracks/sqrt(1.+roof.depth/skinDepth);
                record(leak[side],connect(env.air,env.volume(),0.,gallery.air,gallery.space(r),r.centre,
                                   {gap,0.,.002},dt,-wind,true,driftOnly));
            }
        }
    }

    // Returns long-wave power leaving through the aperture, in W.
    double exchange(const cave::Plan& plan,Column& c,cave::Outside& env,const cave::LightBudget& beam,
                    double infrared,double dt,const soil::Medium& medium,cave::Ports ports={}) {
        using namespace cave;
        light=beam.watts;
        for(auto& q:light) q*=ports.shaft;
        ventilate(plan,env,dt,ports);
        double emitted=0.;
        for(int j=0;j<rooms;++j) {
            const auto& r=plan.room[j];
            auto& z=zone[j];
            auto& gas=z.air;
            const double pressure=z.pressure(r);
            const double h=.56*sqrt(pressure/610.);
            const double airCap=Mixture(gas.gas).capacity;
            // The projected area of talus receives its own share of the
            // absorbed beam. Thermal radiation to other faces is internal.
            auto& floor=z.skin[Floor];
            const auto& base=r.part[Floor];
            const double talus=.08;
            z.stones.advance(talus*base.area,thermal::debris,{floor.t,capacity(floor,base)},
                {gas.t,airCap},medium.conductivity[soil::layer(base.depth)],h,
                light[j*faces+Floor]/base.area,0.,dt,0.);
            double coupling=0.,power=0.,kc[faces],cap[faces];
            for(int f=0;f<faces;++f) {
                auto& s=z.skin[f]; const auto& p=r.part[f];
                cap[f]=capacity(s,p);
                const soil::Contact contact(p.depth);
                const double k=medium.conductivity[soil::layer(p.depth)]*p.area/skinDepth;
                const double rock=contact.temperature(c.subsurface);
                const double kr=k/(1.+dt*k*contact.inverseCapacity(medium.heat)/env.area);
                const double sky=p.sky*ports.shaft;
                const double input=light[j*faces+f]*(f==Floor?1.-talus:1.)+sky*infrared;
                double t=s.t;
                for(int it=0;it<8;++it) {
                    const double cost=(t-s.t)*cap[f]/dt+kr*(t-rock)+sky*ir::emissivity*ir::flux(t)-input;
                    const double change=cost/(cap[f]/dt+kr+4.*sky*ir::emissivity*ir::sigma*t*t*t);
                    t-=change;
                    if(fabs(change)<1.e-9) break;
                }
                emitted+=sky*ir::emissivity*ir::flux(t);
                contact.add(c.subsurface,dt*kr*(t-rock)/env.area,medium.heat);
                s.t=t;
                kc[f]=soil::Reservoir{s.t,cap[f]}.reduced(h*p.area,dt);
                coupling+=kc[f];
                power+=kc[f]*(t-gas.t);
            }
            gas.t+=dt*power/(airCap+dt*coupling);
            for(int f=0;f<faces;++f) {
                auto& s=z.skin[f];
                s.t+=dt*kc[f]*(gas.t-s.t)/cap[f];
            }
            // Reciprocal diffuse view factors A_i A_j / A_total.
            for(int f=0;f<faces;++f) for(int m=0;m<f;++m) {
                auto& a=z.skin[f]; auto& b=z.skin[m];
                const auto& x=r.part[f]; const auto& y=r.part[m];
                const double k=(x.area-x.sky)*(y.area-y.sky)/r.area*radiativeK(a.t,b.t);
                soil::Reservoir{a.t,cap[f]}.exchange({b.t,cap[m]},k,dt);
            }
            for(int f=0;f<faces;++f) {
                seep(z,r,c,r.part[f],env.area,dt);
                frost(z,r,f,.012*sqrt(610./pressure),dt);
            }
        }
        ventilate(plan,env,dt,ports,true);
        return emitted;
    }
};
} // namespace mars
