#include "../platform/resources.hpp"
#include "../sim/core/world.hpp"
#include <charconv>
#include <cstdio>
#include <string_view>

int main(int argc,char** argv) {
    using namespace mars;
    uint64_t ticks=1;
    const bool seasonal=argc==3 && std::string_view(argv[2])=="--seasonal";
    if(argc>1) {
        std::string_view arg(argv[1]);
        const auto end=arg.data()+arg.size();
        const auto parsed=std::from_chars(arg.data(),end,ticks);
        if(parsed.ec!=std::errc{} || parsed.ptr!=end || (argc>2 && !seasonal)) {
            std::fputs("Usage: headless [ticks [--seasonal]]\n",stderr);
            return 2;
        }
    }
    if(!loadPlanet()) { std::fputs("Missing or invalid planet resources\n",stderr); return 3; }
    World world;
    world.integrate(ticks,seasonal);
    const auto budget=world.climate.budget();
    std::printf("ticks=%llu pressure_Pa=%.12g water_kg=%.12g CO2_kg=%.12g\n",
                (unsigned long long)world.ticks,budget.meanPressure(),budget.water(),budget.carbon());
}
