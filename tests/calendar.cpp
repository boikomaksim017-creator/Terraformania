// Independent endpoints are different numerical plans. Polling a fixed
// endpoint must never turn it into two independent calendar requests.
#include "../src/platform/resources.hpp"
#include "../src/storage/format.hpp"
#include "phase_guard.hpp"
#include <algorithm>
#include <cassert>
#include <cstdio>
using namespace mars;
static std::vector<char> image(const World& world) {
    Save saved;
    saved.world=world;
    std::vector<char> data;
    assert(storage::encode(saved,data));
    return data;
}

// Resolve a finite ice layer through local noon. Stop batching on
// the first wet hour and include the intervening winds in the control.
static void checkMelt() {
    World w;
    const auto id=cellIndex(originLon,deg);
    auto& c=w.climate.cells[id];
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
    auto control=w;
    const auto end=uint64_t(round(4.*solSeconds/6.));
    const auto used=w.integratePart(end,true);
    assert(used>0 && used<=2400 && used%600==0);
    for(uint64_t n=0;n<used;n+=600) {
        assert(control.climate.cells[id].liquid==0.);
        control.integrate(600);
    }
    const auto& d=control.climate.cells[id];
    assert(c.liquid>0. && c.ice>0. && c.ground<water::triple);
    assert(c.ground==d.ground && c.liquid==d.liquid && c.ice==d.ice);
    std::printf("Melt at hour %llu: %.9g kg/m2 liquid, %.9g kg/m2 ice, matching hourly world\n",
                (unsigned long long)(used/600),c.liquid,c.ice);
    assert(w.integratePart(end-w.ticks,true)==600);
    control.integrate(600);
    assert(c.liquid==d.liquid && c.ice==d.ice && c.gas==d.gas && c.ground==d.ground);
}

// Exercise the exact clock across a century without claiming a physics run.
static void calendarLimits() {
    static_assert(StepPlan::firstTick(500)==7397937);
    for(uint64_t i=1;i<=uint64_t(ceil(100.*year/solSeconds));++i) {
        const auto first=StepPlan::firstTick(i);
        assert(StepPlan::solAt(first)==i && StepPlan::solAt(first-1)==i-1);
        assert(StepPlan::firstTick(StepPlan::solAt(first)+1)>first);
    }
    World world;
    for(unsigned season=1;season<=400;++season) {
        const auto end=world.nextSeasonTick();
        assert(end>world.ticks);
        world.ticks+=(end-world.ticks)/2;
        assert(world.nextSeasonTick()==end);
        world.ticks=end;
        assert(4*unsigned(world.seconds()/year)+unsigned(Sun(world.seconds()).season(0.))==season);
    }
    assert(world.ticks==uint64_t(ceil(100.*year/6.)));
}

int main() {
    assert(loadPlanet());
    calendarLimits();
    checkPhaseGuard(World{});
    checkMelt();
    {
        World trial,halves;
        trial.integrate(600);
        halves.integrate(300);
        halves.integrate(300);
        // Strong cold-start transient must reject the one-hour solution.
        // Includes the archive, escape ledger, air momentum and caves.
        assert(image(trial)==image(halves));
    }
    {
        World warm;
        warm.climate.illumination=2.;
        assert(warm.integratePart(uint64_t(4.*solSeconds/6.),true)==600);
    }
    // A switch after 42 s must preserve unfinished light, and close
    // every column before the first circulation solve.
    {
        World batch;
        batch.integrate(7);
        assert(batch.climate.cells[0].pending>0.);
        World hourly=batch;
        const auto used=batch.integratePart(59183,true);
        assert(used==2400);
        hourly.integrate(used);
        assert(image(batch)==image(hourly));
        for(const auto& c:batch.climate.cells) assert(c.pending==0.);
        World shortSteps;
        for(int i=0;i<100;++i) shortSteps.integrate(1);
        for(const auto& c:shortSteps.climate.cells) assert(c.pending==0.);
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
    // The first representable tick of the second sol is a shared barrier.
    assert(rock==0. && air==0.);
    assert(image(full)==image(polled) && image(full)==image(split));
}
