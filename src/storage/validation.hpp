#pragma once
#include "format.hpp"
namespace mars::storage {
inline bool validFields(const Save& s) {
    if(!s.world.climate.archive.valid(s.world.seconds())) return false;
    for(const auto& c:s.world.climate.cells) {
        if(!c.valid() || !c.stones.valid() || !c.frost.valid() || !(c.boundT>0. && std::isfinite(c.boundT))) return false;
        bool ok=true;
        fluxes(c.meter,[&](double v){ ok=ok && std::isfinite(v); });
        const auto& m=c.meter;
        if(!(m.solarAir>=0. && m.solarAir<=m.solar-m.reflected+1.e-12*(1.+m.solar))) return false;
        if(!ok || m.seconds<0. || m.solar<0. || m.reflected<0. || m.reflected>m.solar ||
           m.occulted<0. || m.outgoing<0. || m.escape<0. || m.deposit<0. || m.sublime<0. ||
           m.dryIn<0. || m.dryOut<0.) return false;
    }
    return true;
}
} // namespace mars::storage
