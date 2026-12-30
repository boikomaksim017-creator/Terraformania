// Independent endpoints are different numerical plans. Polling a fixed
// endpoint must never turn it into two independent calendar requests.
#include "../src/platform/resources.hpp"
#include "../src/sim/core/world.hpp"
#include <algorithm>
#include <cassert>
#include <cstdio>
using namespace mars;
int main() {
    assert(loadPlanet());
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
