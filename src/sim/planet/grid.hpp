#pragma once
#include "atlas.hpp"
#include "../atmosphere/air.hpp"
#include "../atmosphere/radiation.hpp"
#include "../caves/caverns.hpp"

namespace mars {
// One geometry for all translation units of the standalone grid experiment.
// The application and its saves always keep the original 120 by 60 layout.
#ifdef MARS_GRID_SCALE
constexpr int gridScale=MARS_GRID_SCALE;
#else
constexpr int gridScale=1;
#endif
static_assert(gridScale==1 || gridScale==2 || gridScale==4 || gridScale==8);
constexpr int gridW=120*gridScale,gridH=60*gridScale,cellCount=gridW*gridH;
constexpr double planetArea=2.*tau*radius*radius;
struct Site {
    Vec normal;
    double area,elevation,weight,inertia;
};

inline int cellIndex(double longitude,double latitude) {
    int x=int(positive(longitude)*gridW/tau)%gridW;
    int y=int(clamp((.25-latitude/tau)*gridW,0.,gridH-1.));
    return y*gridW+x;
}

// A single immutable set of measured data per executable. All worlds use
// exactly the same grid, spectra and heights. Access before loading fails.
struct PlanetData {
    Atlas terrain;
    ir::Tables spectra;
    std::vector<Site> sites;
};
enum class Dataset { mola=101,polar,inertia,spectra };
using ReadDataset=bool (*)(Dataset,void*,size_t);
bool initializePlanet(ReadDataset read);
const PlanetData& planetData();
inline const std::vector<Site>& grid() { return planetData().sites; }

} // namespace mars
