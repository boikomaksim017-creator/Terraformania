// Build once with the unmodified v0.19.0 headers and once with the current
// implementation. Compare the complete format-15 files on the same host.
#include "../src/platform/resources.hpp"
#include "../src/storage/save.hpp"
#include <cassert>
#include <chrono>
#include <fstream>
#include <cstdio>
#include <string>
using namespace mars;
int main(int argc,char** argv) {
    assert(argc==2 && loadPlanet());
    const std::string prefix=argv[1];
    Save s;
    auto& w=s.world;
    w.integrate(7);
    assert(w.climate.cells[0].pending>0.);
    assert(storage::write(prefix+"-pending.mars",s));
    w.integrate(600);
    assert(storage::write(prefix+"-hour.mars",s));
    w.integratePart(59183,true);
    assert(storage::write(prefix+"-season.mars",s));
    std::puts("Reference files written");
}
