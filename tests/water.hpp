#pragma once
#include "../src/sim/core/world.hpp"
#include <cassert>
#include <cstdio>

namespace mars {
inline void checkWater(const World& world) {
    namespace h=water;
    assert(std::isnan(h::boiling(600.)));
    assert(fabs(h::sat(h::triple)-h::pt)<.01);
    assert(fabs(h::boiling(907.)-278.72)<.03);
    assert(fabs(h::boiling(101325.)-373.124)<.01);
    assert(fabs(h::sat(293.15)-2339.)<1.);
    assert(h::melt(5.e6)<h::melt(610.));
    // One kg of pure water. A pressure change does not add heat.
    auto half=h::partition(soil::waterCp,.5*h::fusion,1.,h::pt);
    assert(fabs(half.liquid-.5)<1.e-9 && half.t==h::triple);
    auto tray=[](double t,double p,double pv,double dt) {
        return water::contact(soil::waterCp,t,0.,1.,t,10.,10.,dt*1.e-7,
            [=](double) { return water::Pressure{p,pv}; });
    };
    const auto dry=tray(278.,20000.,20.,600.);
    const auto wet=tray(278.,20000.,1000.,600.);
    const auto flash=tray(315.,907.,20.,1.);
    const auto vacuum=tray(275.,300.,10.,1.);
    assert(dry.added<0. && dry.t<278. && wet.added>0. && wet.t>278.);
    assert(fabs(flash.t-h::boiling(907.))<1.e-6 && flash.liquid>0. && flash.liquid<1.);
    assert(vacuum.liquid==0. && vacuum.added<0. && vacuum.added>-1.);
    assert(fabs(h::sat(vacuum.t)-300.)<.001);
    const double energy=h::cp*(315.-flash.t)+flash.added*(latentH2O-h::offset(flash.t));
    assert(fabs(energy)<.001);
    printf("Water 907 Pa flash %.6f K, %.8g kg vapor. At 300 Pa %.6f K, %.6f kg ice\n",
        flash.t,-flash.added,vacuum.t,1.+vacuum.added);

    const auto site=world.climate.at(radial(267.*deg,1.*deg));
    auto uniform=[&](double p,double t) {
        auto c=site;
        c.gas={}; c.gas[N2]=p/gravity;
        c.air=c.nearAir=c.ground=c.boundT=c.core=t;
        c.subsurface.t.fill(t);
        c.bulk=c.loss=c.ice=c.bound=c.haze=c.dry=c.fraction=0.;
        c.stratify();
        c.stones.seed(t); c.meter={};
        for(auto& b:c.strata.bed) b.pore=b.vapour=b.lens=b.liquid=0.;
        return c;
    };
    auto mass=[](const Column& c) {
        return c.gas[Vapour]+c.haze+c.ice+c.liquid+c.sheetMass()+c.bound+c.strata.water();
    };
    // Pressure and humidity are independent. Same dry mass, different
    // vapour inputs. Warm condensate must settle as drops, not snow.
    auto column=uniform(20000.,281.);
    auto& l=column.layers[0];
    l.gas[Vapour]=.3;
    const auto before=l.heat()+latentH2O*l.gas[Vapour];
    vertical::condense(l,20000.);
    assert(l.cloud>0. && l.drops==l.cloud);
    assert(fabs(l.heat()+l.gas[Vapour]*latentH2O+l.drops*h::offset(0.)-before)<1.e-6);
    // Warm pore water then cool again. The same bed retains its mass.
    auto bed=uniform(2.e4,290.);
    auto& b=bed.strata.bed[0];
    b.pore=.1;
    const double u=stats::energy(bed);
    soil::diffuse(bed,20000.,10.);
    bed.collectAir();
    assert(b.liquid>0. && b.ice()==0.);
    assert(fabs(stats::energy(bed)-u)<.01 && fabs(mass(bed)-.1)<1.e-11);
    bed.ground=230.; bed.subsurface.t.fill(230.);
    soil::diffuse(bed,20000.,10.);
    bed.collectAir();
    assert(b.liquid==0. && b.ice()>0. && fabs(mass(bed)-.1)<1.e-11);
    // Local cave pressure comes from the actual gas volume. A finite
    // water film can flash and freeze when most gas is removed.
    const auto& g=cave::plans()[0].room[1];
    auto z=world.climate.caves[0].zone[1];
    auto& wall=z.skin[cave::Wall];
    wall.t=278.;
    wall.ice=.01*g.part[cave::Wall].area;
    z.air.t=278.;
    z.air.gas={};
    auto setP=[&](double p) {
        z.air.gas[N2]=p*z.space(g)*gases[N2].molar/(gasConstant*z.air.t);
    };
    setP(2.e4);
    auto waterKg=[&] { return z.liquid()+z.ice()+z.air.gas[Vapour]; };
    auto joules=[&] { return z.rockHeat(g)+z.air.heat()+z.air.gas[Vapour]*latentH2O; };
    const double original=waterKg(),initial=joules();
    cave::frost(z,g,cave::Wall,.012,1.);
    assert(wall.liquid>0. && wall.ice==0.);
    assert(fabs(waterKg()-original)<1.e-8 && fabs(joules()-initial)<.05);
    wall.t=245.;
    cave::frost(z,g,cave::Wall,.012,1.);
    assert(wall.ice>0. && !wall.liquid && fabs(waterKg()-original)<1.e-8);
    setP(300.);
    wall.t=280.;
    cave::frost(z,g,cave::Wall,.012,1.);
    assert(!wall.liquid && fabs(waterKg()-original)<1.e-8);
    for(double a:{0.,.35,1.}) {
        auto c=uniform(907.,315.);
        c.bulk=a*91700.; c.fraction=a;
        c.frost.water.t.fill(221.); c.glacierT=221.;
        const double start=stats::energy(c);
        Climate::exchange(c,650.,300.);
        const auto& m=c.meter;
        const double gap=stats::energy(c)-start-m.solar+m.outgoing+m.reflected-m.seconds*soil::geothermal;
        printf("Cover %.2f: ground %.3f K sheet %.3f K residual %.8g J/m2\n",a,c.ground,c.glacierT,gap);
        assert(c.valid() && fabs(mass(c)-a*91700.)<1.e-8 && fabs(gap)<.01);
        if(a>0.) assert(c.glacierT<water::triple && c.ground>c.glacierT);
    }
    // A completely exhausted glacier is debited once. Recover sensible
    // heat in meltwater, then let cooling pass through the same law.
    auto edge=uniform(10000.,277.);
    edge.fraction=.25; edge.bulk=.05;
    edge.frost.water.t.fill(280.); edge.glacierT=280.;
    const double start=stats::energy(edge);
    for(int i=0;i<24;++i) Climate::exchange(edge,1600.,300.);
    const auto& m=edge.meter;
    const double gap=stats::energy(edge)-start-m.solar+m.outgoing+m.reflected-m.seconds*soil::geothermal;
    printf("Retreat: mass %.10g kg/m2 liquid %.8g, balance %.8g J/m2\n",mass(edge),edge.liquid,gap);
    assert(edge.valid() && edge.sheetMass()==0. && fabs(mass(edge)-.05)<1.e-9 && fabs(gap)<.05);

    // Reproduce the original overheating regression with time refinement.
    double vapour[5]{},cloud[5]{};
    int sample=0;
    for(int factor:{1,2,3,5}) for(int dt:{3600,900,300,60,5}) {
        auto c=uniform(907.,268.);
        c.ice=2.; c.frost.water.t.fill(268.);
        const double startEnergy=stats::energy(c);
        Climate::PhaseTrace trace;
        for(int s=0;s<21600;s+=dt) {
            Climate::exchange(c,s<10800 ? 450.*factor : 0.,dt,207.,nullptr,0,0.,0.,&trace);
            assert(c.valid() && !c.sheetMass() && fabs(mass(c)-2.)<1.e-9);
            if(c.ice>0. && c.frost.water.t[0]>273.161) printf("Warm ice x%d dt %d s %d ice %.16g water %.16g K %.10g pool %.10g P %.12g\n",factor,dt,s,c.ice,c.liquid,c.frost.water.t[0],c.poolT,Mixture(c.gas).pressure());
            if(c.ice>0.) assert(c.frost.water.t[0]<=water::triple+.001);
        }
        const auto& acc=c.meter;
        const double residual=stats::energy(c)-startEnergy-acc.solar+acc.outgoing+acc.reflected-acc.seconds*soil::geothermal;
        std::printf("Water x%d dt %d s: ice %.9g liquid %.9g peak %.9g vapor %.9g cloud %.9g T %.6g/%.6g/%.6g K gone %.3f s dE %.8g J/m2\n",
            factor,dt,c.ice,c.liquid,trace.peak,c.gas[Vapour],c.haze,c.ground,c.nearAir,c.node(7),trace.gone,residual);
        assert(fabs(residual)<.1);
        assert(fabs(trace.seconds-21600.)<1.e-6);
        if(factor==1) assert(trace.gone<0. && trace.peak==0.);
        if(factor>=3) assert(trace.gone>0. && trace.peak>1.9 && trace.peak<=2.);
        if(factor==3) {
            vapour[sample]=c.gas[Vapour];
            cloud[sample++]=c.haze;
        }
    }
    // With cloud radiation the 5 s reference retains part of the old
    // vapour inventory as condensate. Require BOTH phases to converge.
    assert(sample==5 && fabs(vapour[4]-1.73847)<.003 && fabs(cloud[4]-.17539)<.003);
    for(int i=0;i<4;++i) {
        assert(fabs(vapour[i]-vapour[4])<.03 && fabs(cloud[i]-cloud[4])<.03);
        assert(fabs(vapour[i+1]-vapour[4])<fabs(vapour[i]-vapour[4]));
        assert(fabs(cloud[i+1]-cloud[4])<fabs(cloud[i]-cloud[4]));
    }
}
} // namespace mars
