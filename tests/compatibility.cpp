// Build the same test against the pinned old tree (-DMARS_019) and the
// current implementation. Check migration of a real old writer.
#ifdef MARS_019
#include "save.hpp"
#else
#include "../src/platform/resources.hpp"
#include "../src/storage/save.hpp"
#endif
#include <cassert>
#include <string>
using namespace mars;
int main(int argc,char** argv) {
    assert(argc==3 || argc==4);
#ifdef MARS_019
    assert(atlas.load());
#else
    assert(loadPlanet());
#endif
    Save state;
    if(std::string(argv[1])=="seed") {
        state.world.integrate(7);
        auto& c=state.world.climate.cells[0];
        c.liquid=.125;
        c.poolT=273.16;
        state.world.climate.caves[0].zone[1].skin[cave::Wall].liquid=.005;
        assert(c.pending>0.);
    } else {
        assert(storage::read(argv[1],state));
        assert(state.world.ticks==7 && state.world.climate.cells[0].pending>0.);
        assert(state.world.climate.cells[0].liquid==.125);
        assert(state.world.climate.caves[0].zone[1].skin[cave::Wall].liquid==.005);
#ifndef MARS_019
        for(const auto& c:state.world.climate.cells)
            assert(c.meter.solarAir==.07*c.meter.solar);
        if(argc==4) {
            assert(storage::write(argv[3],state));
            Save resumed;
            assert(storage::read(argv[3],resumed));
            state=std::move(resumed);
        }
#endif
        state.world.integrate(600);
        state.world.integratePart(59183,true);
    }
    assert(storage::write(argv[2],state));
}
