#pragma once
#include "../src/sim/core/world.hpp"
#include <cassert>
#include <cstdio>

namespace mars {
inline void checkBodies(const World& world) {
    using namespace thermal;
    const auto gravel=fragment(0,.01,.005),block=fragment(0,1.,.5);
    assert(fabs(block.mass()/gravel.mass()-1.e6)<1.e-7);
    State a{200.,200.},b=a;
    double ground=200.,air=200.;
    const soil::Reservoir soilContact{ground,4600.},airContact{air,18300.};
    const double initial=gravel.energy(a)+block.energy(b)+ground*4600.+air*18300.;
    double light=0.;
    for(auto body:{&gravel,&block}) {
        auto& sample=body==&gravel?a:b;
        const double ir=body->advance(sample,1.,soilContact,airContact,2.,.56,530.,18.,30.);
        light+=30.*(body->shape.footprint*(530.*(1.-body->material.albedo)+18.*body->material.emissivity)-ir);
    }
    const double total=gravel.energy(a)+block.energy(b)+ground*4600.+air*18300.;
    assert(fabs(total-initial-light)<1.e-5 && a.skin>b.skin && b.skin>b.core);
    const auto prior=a;
    assert(gravel.touch(a,block,b,0.,30.)==0. && a.skin==prior.skin);
    const double before=gravel.energy(a)+block.energy(b);
    assert(gravel.touch(a,block,b,gravel.shape.contact,30.)<0.);
    assert(a.skin<prior.skin && fabs(gravel.energy(a)+block.energy(b)-before)<1.e-6);
    auto pulse=[&](Body body,double pressure) {
        double g=200.,t=200.;
        State state{200.,200.};
        body.advance(state,1.,{g,1.e5},{t,1.e6},2.,.56*sqrt(pressure/610.),530.,18.,120.);
        const auto hot=state;
        body.advance(state,1.,{g,1.e5},{t,1.e6},2.,.56*sqrt(pressure/610.),0.,0.,120.);
        assert(body.energy(state)<body.energy(hot));
        return hot.skin;
    };
    assert(pulse(gravel,610.)>pulse(gravel,100000.));
    assert(pulse(block,610.)!=pulse(fragment(1,1.,.5),610.));
    assert(pulse(block,610.)!=pulse(fragment(0,1.,.12),610.));
    // A cold sheet grows, loses part of its upper layer and is exhausted.
    Wet ice;
    ice.t.fill(148.);
    assert(ice.resize(1500.,1500.23,200.)==0.);
    const double enthalpy=1500.*148.+.23*200.;
    assert(fabs(ice.mean(1500.23)*1500.23-enthalpy)<1.e-8);
    const double lost=ice.resize(1500.23,1250.,190.);
    assert(fabs(lost+1250.*ice.mean(1250.)-enthalpy)<1.e-8);
    assert(fabs(ice.resize(1250.,0.,180.)+lost-enthalpy)<1.e-8);
    auto c=world.climate.cells[0];
    c.dry=.12*densityCO2;
    c.frost.co2.t.fill(150.);
    c.frost.water.t.fill(167.);
    const auto medium=c.medium(grid()[0].inertia);
    const double dt=3600.;
    const soil::Step below(medium,c.subsurface,dt);
    const IceStep linked(c,below,dt);
    const double old=iceEnergy(c);
    auto original=c.subsurface;
    const double top=162.;
    below.finish(c.subsurface,linked.finish(c,top));
    double change=iceEnergy(c)-old;
    for(int j=1;j<=soil::n;++j) change+=medium.heat[j]*(c.node(j)-original.at(j));
    const double energyIn=(soil::geothermal+linked.load*top-linked.source)*dt;
    assert(fabs(change-energyIn)<.01 && c.frost.co2.t[0]>150. && c.frost.water.t[0]<167.);
    assert(std::isfinite(iceAt(c,1000.,.12,1600.)));
    assert(std::isfinite(iceAt(c,1000.,.12,1600.,true)));
    std::printf("Ice and substrate heat residual %.6g J/m2. Gravel %.4f, block %.4f K. Contact and phase inventory passed.\n",
                change-energyIn,prior.skin,b.skin);
    stats::Archive archive;
    stats::Point p=world.climate.archive.recent.last();
    for(int i=0;i<3200;++i) {
        p[stats::Time]=i*solSeconds;
        archive.add(p);
    }
    assert(archive.longTerm.at(0)[stats::Time]==0. && archive.spacing>solSeconds);
    double time=-1.;
    archive.visit(p[stats::Time],4,[&](const auto& v){
        assert(v[stats::Time]>time);
        time=v[stats::Time];
    });
    assert(time==p[stats::Time]);
}
inline void checkAccounts(const World& w) {
    const auto& a=w.climate.archive;
    assert(a.valid(w.seconds()));
    const auto& p=a.recent.last();
    using namespace stats;
    const double incoming=p[Sunlight];
    assert(fabs(incoming-p[Reflected]-p[InAir]-p[OnLand])<1.e-12*incoming);
    assert(fabs(p[Net]*planetArea+p[Infrared]-p[Absorbed])<1.e-12*incoming);
    const double gap=p[Residual]/(planetArea*p[Time]);
    assert(fabs(gap)<.01);
    printf("Energy check %.6g W/m2 residual over %.2f sols, net %.5g W/m2, outgoing %.6g PW\n",
           gap,p[Time]/solSeconds,p[Net],p[Infrared]*1.e-15);
}
} // namespace mars
