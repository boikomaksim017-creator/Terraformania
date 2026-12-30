// Independent endpoints are different numerical plans. Polling a fixed
// endpoint must never turn it into two independent calendar requests.
#include "../src/platform/resources.hpp"
#include "../src/sim/core/world.hpp"
#include <algorithm>
#include <cassert>
#include <cstdio>
using namespace mars;
// Resolve a finite ice layer through local noon. Before horizontal
// exchange the surface must follow the four individual hourly solves.
// Once melting starts the whole next step uses the detailed clock.
static void checkMelt() {
    World w;
    const auto id=cellIndex(originLon,deg);
    auto& c=w.climate.cells[id];
    const auto& g=grid()[id];
    assert(caveCells()[id].empty() && c.sheetMass()==0.);
    c.air=c.nearAir=c.ground=c.boundT=c.core=268.;
    c.subsurface.t.fill(268.);
    c.stones.seed(268.);
    c.dry=c.bound=c.haze=0.;
    c.ice=20.;
    c.frost.water.t.fill(268.);
    c.gas={};
    c.gas[N2]=20000./gravity;
    c.stratify();
    w.climate.illumination=1.5;
    auto control=c;
    for(int j=0;j<4;++j) {
        const double mid=(j+.5)*3600.;
        const Sun sun(mid);
        double loss[cellCount]{};
        eclipseLoss(mid,3600.,loss);
        const double flux=w.climate.illumination*fmax(0.,sun.flux*g.normal.dot(sun.dir)-loss[id]);
        Climate::exchange(control,flux,3600.,g.inertia,&w.climate,id,mid);
    }
    const auto end=uint64_t(round(4.*solSeconds/6.));
    assert(w.integratePart(end,true)==2400);
    assert(c.liquid>0. && c.ice>0. && c.ground<water::triple);
    assert(c.ground==control.ground && c.liquid==control.liquid && c.ice==control.ice);
    std::printf("Four-hour melt: %.9g kg/m2 liquid, %.9g kg/m2 ice, matching hourly light\n",
                c.liquid,c.ice);
    World detailed=w;
    assert(w.integratePart(end-w.ticks,true)==600);
    detailed.integrate(600);
    const auto& d=detailed.climate.cells[id];
    assert(c.liquid==d.liquid && c.ice==d.ice && c.gas==d.gas && c.ground==d.ground);
}

int main() {
    assert(loadPlanet());
    checkMelt();
    {
        World warm;
        warm.climate.illumination=2.;
        assert(warm.integratePart(uint64_t(4.*solSeconds/6.),true)==600);
    }
    World full,polled,split;
    const auto end=uint64_t(round(4.*solSeconds/6.));
    const auto half=uint64_t(round(2.*solSeconds/6.));
    full.integrate(end,true);
    while(polled.ticks<end) polled.integratePart(end-polled.ticks,true);
    split.integrate(half,true);
    split.integrate(end-half,true);
    assert(full.ticks==polled.ticks && full.ticks==split.ticks);
    double rock=0.,air=0.;
    for(int i=0;i<cellCount;++i) {
        const auto& a=full.climate.cells[i];
        const auto& b=polled.climate.cells[i];
        assert(a.gas==b.gas && a.ground==b.ground && a.liquid==b.liquid && a.pending==b.pending);
        rock=std::max(rock,fabs(a.ground-split.climate.cells[i].ground));
    }
    for(int i=0;i<caveCount;++i) for(int j=0;j<cave::rooms;++j) {
        const auto t=full.climate.caves[i].zone[j].air.t;
        assert(t==polled.climate.caves[i].zone[j].air.t);
        air=std::max(air,fabs(t-split.climate.caves[i].zone[j].air.t));
    }
    std::printf("4 vs 2+2 sols: max surface %.6f K, cave air %.6f K\n",rock,air);
    assert(fabs(full.climate.budget().water()/split.climate.budget().water()-1.)<1.e-10);
    // Regression envelope of the original approximation, not an accuracy target.
    assert(rock<6.2 && air<9.7);
}
