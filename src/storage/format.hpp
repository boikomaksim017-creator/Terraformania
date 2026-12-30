#pragma once
#include "../sim/core/world.hpp"
#include "../view/scale.hpp"
#include <cstring>
#include <vector>

namespace mars {
struct Save {
    World world;
    double meridian=-1.;
    double temperature(double x) const { return world.climate.at(Track(meridian).at(x)).ground; }
    int index(double x) const { return int(wrap(x)/step+.5)%count; }
    Camera camera;
    Orbit orbit;
    ScaleMode mode=ScaleMode::ruler;
};

namespace storage {
constexpr uint32_t version=17;
constexpr uint32_t magic=0x5352414d; // MARS, little endian
constexpr size_t legacyBytes=6*sizeof(uint32_t)+sizeof(uint64_t)+(count+3)*sizeof(double);
constexpr size_t v2Bytes=legacyBytes+2*sizeof(uint32_t)+4*sizeof(double);
constexpr size_t v3Bytes=v2Bytes-count*sizeof(double)+3*sizeof(uint32_t)+cellCount*(gasCount+7)*sizeof(double);
constexpr size_t v4Bytes=v3Bytes+(2*cellCount+iceSize)*sizeof(double);
constexpr size_t v5Bytes=v4Bytes+6*cellCount*sizeof(double);
constexpr size_t v6Bytes=v5Bytes+sizeof(uint32_t)+sizeof(double)+sizeof(uint64_t);
constexpr size_t v7Bytes=v6Bytes+3*cellCount*sizeof(double);
constexpr size_t v8Bytes=v6Bytes+(2+layerCount*(gasCount+2))*cellCount*sizeof(double);
constexpr size_t v9Bytes=v8Bytes+2*caveCount*sizeof(double);
constexpr size_t v10Bytes=v9Bytes+(soil::n-1)*cellCount*sizeof(double);
constexpr size_t v11Bytes=v10Bytes+cellCount*((4+soil::beds*(soil::grains+3))*sizeof(double)+sizeof(uint32_t));
constexpr size_t caveValues=2+1+10+cave::patches+cave::rooms*(gasCount+1+2*cave::faces);
constexpr size_t v12Bytes=v11Bytes+(caveValues-2)*caveCount*sizeof(double);
constexpr size_t bankCount=2*thermal::types*thermal::sizes;
constexpr size_t v13Bytes=v12Bytes+sizeof(double)*
    ((bankCount+18+1+11)*cellCount+bankCount*caveCount*cave::rooms+3+
     (1024+680+512)*stats::LegacyFields)+6*sizeof(uint32_t);
constexpr size_t v14Bytes=v13Bytes+caveCount*cave::rooms*
    (sizeof(uint32_t)+(2*cave::faces+9)*sizeof(double));
constexpr size_t v15Bytes=v14Bytes+sizeof(double)*(1+
    cellCount*(3+soil::beds+layerCount)+caveCount*cave::rooms*(cave::faces+1)
    +(1024+680+512)*(stats::Fields-stats::LegacyFields));

constexpr size_t v16Bytes=v15Bytes+cellCount*sizeof(double);
constexpr size_t bytes=v16Bytes+(2*cellCount*layerCount+1)*sizeof(double);

// Indexed by the serialized version. An unknown layout is rejected before
// allocation. Backup suffixes follow the first release that replaced it.
struct Layout { size_t size; const char* backup; };
constexpr Layout layouts[]={
    {0,nullptr},{legacyBytes,".pre-0.7"},{v2Bytes,".pre-0.7"},{v3Bytes,".pre-0.8"},
    {v4Bytes,".pre-0.8.1"},{v5Bytes,".pre-0.9"},{v6Bytes,".pre-0.10"},
    {v7Bytes,".pre-0.11"},{v8Bytes,".pre-0.12"},{v9Bytes,".pre-0.13"},
    {v10Bytes,".pre-0.14"},{v11Bytes,".pre-0.15"},{v12Bytes,".pre-0.17"},
    {v13Bytes,".pre-0.18"},{v14Bytes,".pre-0.19"},{v15Bytes,".pre-0.20"},
    {v16Bytes,".pre-0.21"},{bytes,nullptr}
};
static_assert(sizeof(layouts)/sizeof(Layout)==version+1);
inline const Layout* identify(uintmax_t size) {
    for(unsigned i=1;i<=version;++i) if(layouts[i].size==size) return &layouts[i];
    return nullptr;
}

template<class C,class IO> inline void winds(C& climate,IO io) {
    for(auto& c:climate.cells) for(auto& w:c.wind) {
        io(w.east); io(w.north);
    }
    io(climate.windPotential);
}
template<class C,class IO> inline void phases(C& climate,IO io) {
    io(climate.illumination);
    for(auto& c:climate.cells) {
        io(c.liquid); io(c.poolT); io(c.glacierT);
        for(auto& b:c.strata.bed) io(b.liquid);
        for(auto& l:c.layers) io(l.drops);
    }
    for(auto& state:climate.caves) for(auto& z:state.zone) {
        for(auto& s:z.skin) io(s.liquid);
        io(z.test.patch.liquid);
    }
}
template<class C,class IO> inline void walls(C& climate,IO io) {
    for(auto& state:climate.caves) for(auto& z:state.zone) {
        for(auto& s:z.skin) { io(s.middle); io(s.inner); }
        auto& e=z.test;
        io(e.installed); io(e.patch.t); io(e.patch.ice); io(e.patch.middle); io(e.patch.inner);
        io(e.body.skin); io(e.body.core); io(e.watts); io(e.remaining); io(e.spent);
    }
}
template<class M,class IO> inline void fluxes(M& m,IO io) {
    io(m.seconds); io(m.solar); io(m.reflected); io(m.outgoing); io(m.occulted);
    io(m.latent); io(m.deposit); io(m.sublime); io(m.dryIn); io(m.dryOut); io(m.escape);
}
template<class C,class IO> inline void material(C& climate,IO io) {
    auto bank=[&](auto& b){for(auto& x:b.items) {io(x.skin); io(x.core);}};
    for(auto& c:climate.cells) {
        bank(c.stones);
        for(auto& t:c.frost.co2.t) io(t);
        for(auto& t:c.frost.water.t) io(t);
        io(c.boundT);
        fluxes(c.meter,io);
    }
    for(auto& state:climate.caves) for(auto& z:state.zone) bank(z.stones);
    io(climate.archive.spacing); io(climate.archive.origin); io(climate.archive.integral);
}
template<int N,class IO> inline void putSeries(const stats::Series<N>& s,IO put,int fields=stats::Fields) {
    put(s.first); put(uint32_t(s.values.size()));
    for(auto& p:s.values) for(int j=0;j<fields;++j) put(p[j]);
    for(size_t i=s.values.size();i<N;++i) for(int j=0;j<fields;++j) put(0.);
}
template<int N,class IO> inline bool getSeries(stats::Series<N>& s,IO get,int fields=stats::Fields) {
    uint32_t size;
    get(s.first); get(size);
    if(!size || size>N) return false;
    s.values.resize(size);
    for(auto& p:s.values) for(int j=0;j<fields;++j) get(p[j]);
    for(size_t i=size;i<N;++i) for(int j=0;j<fields;++j) {
        double zero;
        get(zero);
        if(zero!=0.) return false;
    }
    return true;
}

template<class C,class IO> inline void interior(C& state,IO io) {
    io(state.outside); io(state.outsideT); io(state.wind);
    io(state.entry.net); io(state.entry.both);
    for(auto& d:state.duct) { io(d.net); io(d.both); }
    for(auto& d:state.leak) { io(d.net); io(d.both); }
    for(auto& q:state.light) io(q);
    for(auto& z:state.zone) {
        for(auto& mass:z.air.gas) io(mass);
        io(z.air.t);
        for(auto& s:z.skin) { io(s.t); io(s.ice); }
    }
}
template<class C,class IO> inline void geology(C& c,IO io) {
    auto& g=c.strata;
    io(g.calibration); io(g.stone); io(g.exposure); io(g.drive); io(g.work);
    for(auto& b:g.bed) {
        for(auto& v:b.kg) io(v);
        io(b.pore); io(b.lens); io(b.vapour);
    }
}
template<class C,class IO> inline void profile(C& c,IO io) {
    io(c.pending); io(c.sunlight);
    for(auto& l:c.layers) {
        for(auto& v:l.gas) io(v);
        io(l.temperature); io(l.cloud);
    }
}
// The 10 cm node already occupies the legacy thermal field.
template<class C,class IO> inline void depths(C& c,IO io) {
    for(int j=1;j<=soil::n;++j) if(j!=soil::tenCm) io(c.subsurface.at(j));
}
template<class C,class IO> inline void thermal(C& c,IO io) {
    io(c.subsurface.at(soil::tenCm)); io(c.nearAir);
    io(c.minGround); io(c.maxGround); io(c.minAir); io(c.maxAir);
}
template<class C,class IO> inline void visit(C& c,IO io) {
    for(auto& v:c.gas) io(v);
    io(c.ground); io(c.air); io(c.dry); io(c.ice); io(c.bound); io(c.haze); io(c.dust);
}
inline uint32_t checksum(const std::vector<char>& data) {
    uint32_t h=2166136261u;
    for(size_t i=0;i<data.size()-sizeof(uint32_t);++i)
        h=(h^static_cast<unsigned char>(data[i]))*16777619u;
    return h;
}

bool valid(const Save&);
bool encode(const Save&,std::vector<char>&);
bool decode(const std::vector<char>&,Save&);
} // namespace storage
} // namespace mars
