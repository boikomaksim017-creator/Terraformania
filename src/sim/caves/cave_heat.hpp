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
    auto& s=z.surface(face);
    auto& gas=z.air;
    const auto p=z.part(g,face);
    const double volume=z.space(g),cap=capacity(s,p)-water::extra*s.liquid;
    const double coefficient=gasConstant*gas.t/(gases[Vapour].molar*volume);
    const double dry=gas.pressure(volume)-coefficient*gas.gas[Vapour];
    const auto change=water::contact(cap,s.t,s.ice,s.liquid,gas.t,gas.gas[Vapour],
        volume*densityIce,speed*p.area*dt/(volume*coefficient),[&](double q) {
            const double pv=(gas.gas[Vapour]-q)*coefficient;
            return water::Pressure{dry+pv,pv};
        });
    const double mass=change.added;
    s.t=change.t;
    s.ice=(s.ice+s.liquid+mass)-change.liquid;
    s.liquid=change.liquid;
    gas.gas[Vapour]-=mass;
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
    double liquid() const { return zone[0].liquid()+zone[1].liquid()+zone[2].liquid(); }
    double meanWall(const cave::Plan& plan) const {
        double q=0.;
        for(int j=0;j<cave::rooms;++j) for(int f=0;f<cave::faces;++f)
            q+=zone[j].average(plan.room[j],f).t*plan.room[j].part[f].area;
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
            for(auto& s:z.skin) if(!s.valid()) return false;
            if(!z.test.valid(plan.room[j].part[cave::Wall])) return false;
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
                s.uniform(oldT>0. ? oldT : soil::Contact(p.depth).temperature(c.subsurface));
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
        const auto v=env.velocity;
        wind=v.speed(); outside=env.p; outsideT=env.air.t;
        // Horizontal wind is tangent to the circular skylight. Model
        // the fracture vents as facing opposite ends of the tube.
        const double along=v.east*plan.east+v.north*plan.north;
        const double across=v.east*plan.north-v.north*plan.east;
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
                          {plan.mouth*ports.shaft,0.,2.*radiusM},dt,{0.,wind},true,driftOnly));
            for(int side=0;side<2;++side) {
                const int j=2*side;
                auto& gallery=zone[j]; const auto& r=plan.room[j];
                record(duct[side],connect(mid.air,mid.space(hub),hub.centre,gallery.air,gallery.space(r),
                                   r.centre,plan.passage[side],dt,{},false,driftOnly));
                const auto& roof=r.part[Ceiling];
                const double gap=2.e-6*roof.area*ports.cracks/sqrt(1.+roof.depth/skinDepth);
                record(leak[side],connect(env.air,env.volume(),0.,gallery.air,gallery.space(r),r.centre,
                                   {gap,0.,.002},dt,{side ? -along : along,across},true,driftOnly));
            }
        }
    }

    // Returns long-wave power leaving through the aperture, in W.
    double exchange(const cave::Plan& plan,Column& c,cave::Outside& env,const cave::LightBudget& beam,
                    double infrared,double dt,const soil::Medium& medium,cave::Ports ports={}) {
        if(!zone[0].test.installed && !zone[1].test.installed && !zone[2].test.installed)
            return substep(plan,c,env,beam,infrared,dt,medium,ports);
        double energy=0.;
        cave::Flow inlet{},links[2]{},cracks[2]{};
        for(double left=dt;left>0.;) {
            double step=left;
            for(const auto& z:zone) step=z.test.interval(step);
            energy+=step*substep(plan,c,env,beam,infrared,step,medium,ports);
            auto add=[&](cave::Flow& total,cave::Flow flow) {
                total.net+=flow.net*step/dt; total.both+=flow.both*step/dt;
            };
            add(inlet,entry);
            for(int i=0;i<2;++i) { add(links[i],duct[i]); add(cracks[i],leak[i]); }
            left-=step;
        }
        entry=inlet;
        for(int i=0;i<2;++i) { duct[i]=links[i]; leak[i]=cracks[i]; }
        return energy/dt;
    }
private:
    double substep(const cave::Plan& plan,Column& c,cave::Outside& env,const cave::LightBudget& beam,
                   double infrared,double dt,const soil::Medium& medium,cave::Ports ports) {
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
            const int count=faces+int(z.test.installed);
            if(z.test.installed) {
                z.test.advance({gas.t,airCap},{floor.t,capacity(floor,base)},h,
                    medium.conductivity[soil::layer(r.part[Wall].depth)],dt);
            }
            double coupling=0.,power=0.,kc[faces+1],cap[faces+1];
            SurfacePart parts[faces+1];
            for(int f=0;f<count;++f) {
                auto& s=z.surface(f);
                parts[f]=z.part(r,f);
                const auto& p=parts[f];
                const int face=f==faces ? Wall : f;
                cap[f]=capacity(s,p);
                const double sky=p.sky*ports.shaft;
                const double sunlight=light[j*faces+face]*(p.area/r.part[face].area);
                const double input=sunlight*(f==Floor?1.-talus:1.)+sky*infrared;
                emitted+=conduct(s,p,c,medium,env.area,input,sky,dt);
                kc[f]=soil::Reservoir{s.t,cap[f]}.reduced(h*p.area,dt);
                coupling+=kc[f];
                power+=kc[f]*(s.t-gas.t);
            }
            gas.t+=dt*power/(airCap+dt*coupling);
            for(int f=0;f<count;++f) {
                auto& s=z.surface(f);
                s.t+=dt*kc[f]*(gas.t-s.t)/cap[f];
            }
            // Reciprocal diffuse view factors A_i A_j / A_total.
            for(int f=0;f<count;++f) for(int m=0;m<f;++m) {
                auto& a=z.surface(f); auto& b=z.surface(m);
                const auto& x=parts[f]; const auto& y=parts[m];
                const double k=(x.area-x.sky)*(y.area-y.sky)/r.area*radiativeK(a.t,b.t);
                soil::Reservoir{a.t,cap[f]}.exchange({b.t,cap[m]},k,dt);
            }
            for(int f=0;f<count;++f) {
                seep(z,r,c,parts[f],env.area,dt);
                frost(z,r,f,.012*sqrt(610./pressure),dt);
            }
        }
        ventilate(plan,env,dt,ports,true);
        return emitted;
    }
};
} // namespace mars
