#include "../src/sim/core/world.hpp"
#include "../src/platform/resources.hpp"
#include <cassert>
#include <stdexcept>
#include <cstdio>
int main() {
    using namespace mars;
    for(int missing=101;missing<=104;++missing) {
        static int fail=0;
        fail=missing;
        assert(!initializePlanet([](Dataset id,void*,size_t){return int(id)!=fail;}));
        bool rejected=false;
        try { (void)grid(); } catch(const std::logic_error&) { rejected=true; }
        assert(rejected);
    }
    assert(loadPlanet());
    const auto* first=&planetData();
    assert(loadPlanet() && first==&planetData());
    assert(grid().size()==cellCount && atlas().elevation(226.2*deg,18.65*deg)>19000.);
    for(const auto& site:grid()) assert(site.area>0 && site.elevation!=0 && site.inertia>0);
    std::puts("Missing data rejected. Retry and immutable grid passed.");
}
