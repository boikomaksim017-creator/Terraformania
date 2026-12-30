#include "format.hpp"

namespace mars::storage {


bool encode(const Save& s,std::vector<char>& data) {
    if(!valid(s)) return false;
    data.clear();
    data.reserve(bytes);
    auto put=[&](auto v){
        const auto p=reinterpret_cast<const char*>(&v);
        data.insert(data.end(),p,p+sizeof(v));
    };
    put(magic); put(version); put(uint32_t(count));
    put(uint32_t(s.mode)); put(uint32_t(s.world.paused)); put(s.world.ticks);
    put(s.camera.x); put(s.camera.span); put(s.camera.shift);
    put(uint32_t(s.orbit.enabled)); put(uint32_t(s.world.speed)); put(s.meridian);
    put(s.orbit.longitude); put(s.orbit.latitude); put(s.orbit.zoom);
    put(uint32_t(gridW)); put(uint32_t(gridH)); put(uint32_t(gasCount));
    for(const auto& c:s.world.climate.cells) visit(c,put);
    for(const auto& c:s.world.climate.cells) { put(c.loss); put(c.core); }
    for(double h:s.world.climate.sheet.h) put(h);
    for(const auto& c:s.world.climate.cells) thermal(c,put);
    put(uint32_t(s.orbit.target));
    put(s.world.climate.history.escaped);
    put(s.world.climate.history.start);
    for(const auto& c:s.world.climate.cells) profile(c,put);
    for(const auto& state:s.world.climate.caves) interior(state,put);
    for(const auto& c:s.world.climate.cells) depths(c,put);
    for(const auto& c:s.world.climate.cells) geology(c,put);
    material(s.world.climate,put);
    const auto& a=s.world.climate.archive;
    putSeries(a.recent,put); putSeries(a.annual,put); putSeries(a.longTerm,put);
    walls(s.world.climate,put);
    phases(s.world.climate,put);
    for(const auto& c:s.world.climate.cells) put(c.meter.solarAir);
    winds(s.world.climate,put);
    if(data.size()!=bytes-4) return false;
    put(uint32_t(0));
    const auto hash=checksum(data);
    memcpy(data.data()+bytes-4,&hash,4);
    return true;
}
} // namespace mars::storage
