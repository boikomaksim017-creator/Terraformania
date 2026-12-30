// Build the same test against the pinned old tree (-DMARS_020) and the
// current implementation. Check migration of a real old writer.
#ifdef MARS_020
#include "platform/resources.hpp"
#include "storage/save.hpp"
#else
#include "../src/platform/resources.hpp"
#include "../src/storage/save.hpp"
#endif
#include <cassert>
#include <string>
#include <utility>
using namespace mars;
int main(int argc,char** argv) {
    assert(argc==3 || argc==4);
    assert(loadPlanet());
    Save state;
#ifdef MARS_020
    static_assert(storage::version==16);
    assert(std::string(argv[1])=="seed");
    state.world.integrate(7);
    auto& c=state.world.climate.cells[0];
    c.liquid=.125;
    c.poolT=273.16;
    state.world.climate.caves[0].zone[1].skin[cave::Wall].liquid=.005;
    assert(c.pending>0.);
#else
    assert(storage::read(argv[1],state));
    assert(state.world.ticks==7 && state.world.climate.cells[0].pending>0.);
    assert(state.world.climate.windPotential==0.);
    assert(state.world.climate.cells[0].liquid==.125);
    assert(state.world.climate.caves[0].zone[1].skin[cave::Wall].liquid==.005);
    for(const auto& c:state.world.climate.cells)
        for(const auto& w:c.wind) assert(w.east==0. && w.north==0.);
    if(argc==4) {
        assert(storage::write(argv[3],state));
        Save resumed;
        assert(storage::read(argv[3],resumed));
        state=std::move(resumed);
    }
    state.world.integrate(600);
    state.world.integratePart(59183,true);
#endif
    assert(storage::write(argv[2],state));
}
