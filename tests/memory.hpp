#pragma once
#include "../src/sim/core/world.hpp"
#include <cassert>
#include <cstdio>

namespace mars {
inline void checkMemory(const World& world) {
    using namespace cave;
    // A one-square-metre plot in isolation. Neumann boundary pulse, then
    // free decay. Subtract an unforced column with the same geothermal flux.
    const auto& original=world.climate.at(radial(85.5*deg,43.5*deg));
    const auto material=original.medium(207.);
    auto pulse=[&](double dt) {
        auto plot=original,control=original;
        auto step=[&](Column& c,double power) {
            soil::Step down(material,c.subsurface,dt);
            c.ground=(material.heat[0]*c.ground/dt+down.source+power)/(material.heat[0]/dt+down.load);
            down.finish(c.subsurface,c.ground);
        };
        double high[3]{},when[3]{};
        const int node[]={0,7,soil::tenCm};
        for(double time=dt;time<=360000.;time+=dt) {
            step(plot,time<=3600.?30.:0.);
            step(control,0.);
            for(int j=0;j<3;++j) {
                const double change=plot.node(node[j])-control.node(node[j]);
                if(change>high[j]) { high[j]=change; when[j]=time; }
            }
        }
        double heat=0.;
        for(int i=0;i<=soil::n;++i) heat+=material.heat[i]*(plot.node(i)-control.node(i));
        std::printf("Soil pulse %.0f s: peak K %.5g / %.5g / %.5g at %.0f / %.0f / %.0f s, residual %.6g J\n",
                    dt,high[0],high[1],high[2],when[0],when[1],when[2],heat-108000.);
        assert(fabs(heat-108000.)<1. && high[0]>high[1] && high[1]>high[2] && high[2]>0.);
        assert(when[0]==3600. && when[0]<when[1] && when[1]<when[2] && when[2]<360000.);
        return high[0];
    };
    const double fine=pulse(30.);
    assert(fabs(pulse(300.)/fine-1.)<.08);

    // Independent heat and mass balance, including the exterior gas,
    // gallery frost, mineral matrix, pore water and the power supply.
    struct Result { double body,front,middle,back,gas,frost,late,lateBack; };
    auto run=[&](int id,Gas species,double pressure,double temperature,Ports ports,double power,double dt) {
        const auto& plan=plans()[id];
        const auto& geom=caverns()[id];
        auto site=grid()[cellIndex(geom.site.longitude(),geom.site.latitude())];
        site.area=3.*plan.area;
        auto c=world.climate.at(geom.site);
        c.gas={}; c.gas[species]=pressure/gravity;
        c.ground=c.air=c.nearAir=temperature; c.subsurface.t.fill(temperature); c.stratify();
        CaveState state;
        state.fill(plan,c,site);
        auto& z=state.zone[0];
        const auto& room=plan.room[0];
        z.skin[Wall].ice=.01*room.part[Wall].area;
        const double ice=state.ice(),rock=z.rockHeat(room);
        constexpr double budget=400.*3617.; // exhaustion is inside a time step
        assert(z.install(room,power,budget) && !z.install(room,power,budget));
        assert(fabs(rock-z.rockHeat(room))<.01 && fabs(state.ice()-ice)<1.e-10);
        Outside env(c,site,plan.elevation,.0001,2.*geom.mouth);
        const auto exterior=env.air;
        const auto base=c;
        const auto initial=state;
        double emitted=0.;
        auto advance=[&](double duration) {
            while(duration>0.) {
                const double step=std::min(dt,duration);
                emitted+=step*state.exchange(plan,c,env,{},0.,step,c.medium(site.inertia),ports);
                duration-=step;
                assert(state.valid(plan));
            }
        };
        advance(3617.);
        const auto& e=z.test;
        Result result{e.body.skin,e.patch.t,e.patch.middle,e.patch.inner,z.air.t,e.patch.ice,0.,0.};
        assert(e.spent==(power?budget:0.) && e.remaining+e.spent==budget);
        advance(7200.);
        result.late=e.body.skin; result.lateBack=e.patch.inner;
        assert(e.spent==(power?budget:0.));
        double balance=emitted+env.air.heat()-exterior.heat();
        Inventory delta{};
        for(int k=0;k<gasCount;++k) delta[k]=env.air.gas[k]-exterior.gas[k];
        for(int j=0;j<rooms;++j) {
            const auto& a=initial.zone[j]; const auto& b=state.zone[j];
            const auto& r=plan.room[j];
            balance+=b.air.heat()-a.air.heat()+b.rockHeat(r)-a.rockHeat(r);
            const double area=.08*r.part[Floor].area;
            balance+=b.stones.energy(area,thermal::debris)-a.stones.energy(area,thermal::debris);
            for(int k=0;k<gasCount;++k) delta[k]+=b.air.gas[k]-a.air.gas[k];
        }
        balance+=e.plate.energy(e.body)-e.plate.energy(initial.zone[0].test.body)-e.spent;
        balance-=(state.ice()-ice)*latentH2O;
        delta[Vapour]+=state.ice()-ice;
        for(int j=0;j<soil::beds;++j) {
            const auto& bed=c.strata.bed[j]; const auto& prior=base.strata.bed[j];
            const double moved=(bed.vapour-prior.vapour)*site.area;
            delta[Vapour]+=moved;
            balance+=moved*soil::waterCp*c.meanBed(j);
            for(int i=soil::first[j];i<soil::first[j+1];++i)
                balance+=prior.capacity()*site.area*soil::dz(i)/soil::width(j)*(c.node(i)-base.node(i));
        }
        std::printf("Cave %d %.0f Pa %.0f W dt %.0f: body %.6f / rock %.6f %.6f %.6f / air %.8f K, frost %.6g g, late %.6f %.6f K, dE %.5g J, dH2O %.5g kg\n",
                    id+1,pressure,power,dt,result.body,result.front,result.middle,result.back,result.gas,
                    1000.*result.frost,result.late,result.lateBack,balance,delta[Vapour]);
        for(double d:delta) assert(fabs(d)<1.e-6);
        assert(fabs(balance)<50.);
        return result;
    };
    const auto reference=run(0,CO2,610.,200.,{0.,0.},0.,60.);
    const auto hot=run(0,CO2,610.,200.,{0.,0.},400.,60.);
    assert(hot.body>hot.front && hot.front>hot.middle && hot.middle>hot.back && hot.back>reference.back);
    assert(hot.gas>reference.gas && hot.frost<reference.frost && hot.late<hot.body && hot.lateBack>hot.back);
    const auto fast=run(0,CO2,610.,200.,{0.,0.},400.,3600.);
    const auto slow=run(0,CO2,610.,200.,{0.,0.},400.,10.);
    assert(fabs(fast.front-hot.front)<1.e-8 && fabs(fast.front-slow.front)<.2);
    const auto open=run(0,CO2,610.,200.,{},400.,60.);
    const auto other=run(0,N2,610.,200.,{},400.,60.);
    const auto dense=run(0,N2,100000.,200.,{},400.,60.);
    assert(open.gas!=hot.gas && open.gas!=other.gas && dense.body<other.body);
    const auto warm=run(1,N2,6000.,235.,{},400.,3600.);
    assert(warm.body>warm.late);
}
} // namespace mars
