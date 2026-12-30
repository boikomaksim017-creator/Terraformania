#pragma once
#ifdef _WIN32
#ifndef NOMINMAX
#define NOMINMAX
#endif
#include <windows.h>
#endif
#include "world.hpp"
#include "scale.hpp"
#include <chrono>
#include <filesystem>
#include <fstream>
#include <string>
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
namespace fs=std::filesystem;
constexpr uint32_t version=15;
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
constexpr size_t bytes=v14Bytes+sizeof(double)*(1+
    cellCount*(3+soil::beds+layerCount)+caveCount*cave::rooms*(cave::faces+1)
    +(1024+680+512)*(stats::Fields-stats::LegacyFields));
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
inline bool valid(const Save& s) {
    if(!(s.camera.x>=0 && s.camera.x<length &&
         s.camera.span>=Camera::minSpan && s.camera.span<=radius*1000. &&
         s.camera.shift>=-.51 && s.camera.shift<=.40) ||
       s.mode<ScaleMode::ruler || s.mode>ScaleMode::hidden || s.world.ticks>1000000000000ULL) return false;
    if(!(s.world.speed>=0 && s.world.speed<4 &&
         (s.meridian==-1 || (s.meridian>=0 && s.meridian<=tau)) &&
         s.orbit.longitude>=0 && s.orbit.longitude<=tau &&
         fabs(s.orbit.latitude)<=tau*.25 && s.orbit.zoom>=Orbit::minZoom && s.orbit.zoom<=Orbit::maxZoom)) return false;
    if(s.orbit.target<0 || s.orbit.target>2 ||
       (s.orbit.target && (!s.orbit.enabled || s.orbit.zoom<.25 || s.orbit.zoom>2.5))) return false;
    if(!(s.world.climate.illumination>0. && std::isfinite(s.world.climate.illumination))) return false;
    const auto& history=s.world.climate.history;
    if(!(history.escaped>=0 && history.escaped<=s.world.seconds() &&
         history.start<=history.impacts && history.impacts==Impact::countAt(s.world.ticks))) return false;
    if(s.world.climate.cells.size()!=cellCount || s.world.climate.sheet.h.size()!=iceSize) return false;
    if(s.world.climate.caves.size()!=caveCount) return false;
    for(int id=0;id<caveCount;++id) if(!s.world.climate.caves[id].valid(cave::plans()[id])) return false;
    for(double h:s.world.climate.sheet.h) if(!(h>=0 && h<12000.)) return false;
    if(!s.world.climate.archive.valid(s.world.seconds())) return false;
    for(const auto& c:s.world.climate.cells) {
        if(!c.valid() || !c.stones.valid() || !c.frost.valid() || !(c.boundT>0. && std::isfinite(c.boundT))) return false;
        bool ok=true;
        fluxes(c.meter,[&](double v){ ok=ok && std::isfinite(v); });
        const auto& m=c.meter;
        if(!ok || m.seconds<0. || m.solar<0. || m.reflected<0. || m.reflected>m.solar ||
           m.occulted<0. || m.outgoing<0. || m.escape<0. || m.deposit<0. || m.sublime<0. ||
           m.dryIn<0. || m.dryOut<0.) return false;
    }
    return true;
}
inline bool write(const fs::path& path,const Save& s) {
    if(path.empty() || !valid(s)) return false;
    std::vector<char> data;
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
    if(data.size()!=bytes-4) return false;
    put(uint32_t(0));
    const auto hash=checksum(data);
    memcpy(data.data()+bytes-4,&hash,4);
    // Retain a v0.5–v0.18 file once, before the first format upgrade.
    std::error_code err;
    const auto old=fs::file_size(path,err);
    if(!err && (old==legacyBytes || old==v2Bytes || old==v3Bytes || old==v4Bytes || old==v5Bytes || old==v6Bytes || old==v7Bytes || old==v8Bytes || old==v9Bytes || old==v10Bytes || old==v11Bytes || old==v12Bytes || old==v13Bytes || old==v14Bytes)) {
        auto backup=path;
        backup+=(old==v14Bytes ? ".pre-0.19" : old==v13Bytes ? ".pre-0.18" : old==v12Bytes ? ".pre-0.17" : old==v11Bytes ? ".pre-0.15" : old==v10Bytes ? ".pre-0.14" : old==v9Bytes ? ".pre-0.13" : old==v8Bytes ? ".pre-0.12" : old==v7Bytes ? ".pre-0.11" : old==v6Bytes ? ".pre-0.10" : old==v5Bytes ? ".pre-0.9" : old==v4Bytes ? ".pre-0.8.1" : old==v3Bytes ? ".pre-0.8" : ".pre-0.7");
        fs::copy_file(path,backup,fs::copy_options::skip_existing,err);
        if(err) return false;
    }
    auto temp=path;
#ifdef _WIN32
    temp+=L"."+std::to_wstring(GetCurrentProcessId())+L".tmp";
#else
    temp+=".tmp";
#endif
    std::ofstream out(temp,std::ios::binary|std::ios::trunc);
    if(!out) return false;
    out.write(data.data(),std::streamsize(data.size()));
    out.close();
    if(out) {
#ifdef _WIN32
        if(MoveFileExW(temp.c_str(),path.c_str(),MOVEFILE_REPLACE_EXISTING|MOVEFILE_WRITE_THROUGH)) return true;
#else
        std::error_code ec;
        fs::rename(temp,path,ec);
        if(!ec) return true;
#endif
    }
    std::error_code ignored;
    fs::remove(temp,ignored);
    return false;
}
inline bool read(const fs::path& path,Save& dest) {
    std::ifstream in(path,std::ios::binary|std::ios::ate);
    const auto size=std::streamoff(in.tellg());
    if(size!=std::streamoff(bytes) && size!=std::streamoff(v14Bytes) && size!=std::streamoff(v13Bytes) && size!=std::streamoff(v12Bytes) && size!=std::streamoff(v11Bytes) && size!=std::streamoff(v10Bytes) && size!=std::streamoff(v9Bytes) && size!=std::streamoff(v8Bytes) && size!=std::streamoff(v7Bytes) && size!=std::streamoff(v6Bytes) && size!=std::streamoff(v5Bytes) && size!=std::streamoff(v4Bytes) && size!=std::streamoff(v3Bytes) &&
        size!=std::streamoff(legacyBytes) && size!=std::streamoff(v2Bytes)) return false;
    std::vector<char> data(static_cast<size_t>(size));
    in.seekg(0);
    if(!in.read(data.data(),size)) return false;
    uint32_t expected;
    memcpy(&expected,data.data()+size-4,4);
    if(checksum(data)!=expected) return false;
    size_t off=0;
    auto get=[&](auto& v){
        memcpy(&v,data.data()+off,sizeof(v));
        off+=sizeof(v);
    };
    uint32_t tag,format,n,mode,paused;
    get(tag); get(format); get(n); get(mode); get(paused);
    if(tag!=magic || !((format==version && data.size()==bytes) || (format==14 && data.size()==v14Bytes) || (format==13 && data.size()==v13Bytes) || (format==12 && data.size()==v12Bytes) || (format==11 && data.size()==v11Bytes) || (format==10 && data.size()==v10Bytes) || (format==9 && data.size()==v9Bytes) || (format==8 && data.size()==v8Bytes) || (format==7 && data.size()==v7Bytes) || (format==6 && data.size()==v6Bytes) || (format==5 && data.size()==v5Bytes) || (format==4 && data.size()==v4Bytes) ||
        (format==3 && data.size()==v3Bytes) ||
        (format==1 && data.size()==legacyBytes) || (format==2 && data.size()==v2Bytes)) || n!=count || mode>2 || paused>1) return false;
    Save s;
    s.world.paused=paused!=0;
    s.mode=ScaleMode(mode);
    get(s.world.ticks); get(s.camera.x); get(s.camera.span); get(s.camera.shift);
    s.world.climate.history.impacts=Impact::countAt(s.world.ticks);
    std::vector<double> legacy;
    if(format<3) {
        legacy.resize(count);
        for(double& k:legacy) {
            get(k);
            if(!(k>=0 && k<=1000)) return false;
        }
    }
    if(format>=2) {
        uint32_t enabled,speed;
        get(enabled); get(speed);
        if(enabled>1 || speed>3) return false;
        s.orbit.enabled=enabled!=0; s.world.speed=int(speed);
        get(s.meridian); get(s.orbit.longitude); get(s.orbit.latitude); get(s.orbit.zoom);
    }
    if(format>=3) {
        uint32_t w,h,ng;
        get(w); get(h); get(ng);
        if(w!=gridW || h!=gridH || ng!=gasCount) return false;
        auto& climate=s.world.climate;
        for(auto& c:climate.cells) visit(c,get);
        if(format==3) {
            // Replace only the old synthetic equinox pedestal; carry over
            // net accumulation or erosion, gases, temperatures and CO2.
            for(int i=0;i<cellCount;++i) {
                auto& c=climate.cells[i];
                if(!c.validBase()) return false;
                const auto& site=grid()[i];
                const double lat=site.normal.latitude()/deg;
                const double plateau=site.elevation*.001+(lat>0 ? 3.75 : -3.25);
                const double polar=smooth((fabs(lat)-77.)/5.)*smooth(.54+plateau*1.35);
                const double delta=c.ice-densityIce*polar*(lat>0 ? 700. : 850.);
                c.loss=clamp(-delta,0.,c.bulk);
                c.ice=fmax(0.,delta);
            }
        } else {
            for(auto& c:climate.cells) { get(c.loss); get(c.core); }
            for(double& thickness:climate.sheet.h) get(thickness);
            climate.sheet.collect(climate.cells);
        }
    } else {
        // Old saves only contain one line of surface temperatures. Bootstrap
        // the surrounding season, then assimilate each sampled cell once.
        if(!valid(s)) return false;
        const Track track(s.meridian);
        const uint64_t target=s.world.ticks;
        s.world.ticks=uint64_t(fmod(s.world.seconds(),year)/6.);
        const auto elapsed=s.world.ticks;
        s.world.ticks=0;
        s.world.integrate(elapsed,true);
        s.world.ticks=target;
        std::vector<double> sum(cellCount);
        std::vector<int> hits(cellCount);
        for(int i=0;i<count;++i) {
            Vec p=track.at(i*step);
            int k=cellIndex(p.longitude(),p.latitude());
            sum[k]+=legacy[i]; ++hits[k];
        }
        for(int i=0;i<cellCount;++i) if(hits[i]) s.world.climate.cells[i].ground=sum[i]/hits[i];
    }
    if(format>=5) {
        for(auto& c:s.world.climate.cells) thermal(c,get);
    } else {
        for(auto& c:s.world.climate.cells) {
            c.subsurface.at(soil::tenCm)=.5*(c.ground+c.air);
            c.nearAir=.75*c.ground+.25*c.air;
            c.observe(c.nearAir,true);
        }
    }
    auto& history=s.world.climate.history;
    history.impacts=Impact::countAt(s.world.ticks);
    if(format>=6) {
        uint32_t target;
        get(target);
        if(target>2) return false;
        s.orbit.target=int(target);
        get(history.escaped); get(history.start);
        if(format==7) for(int i=0;i<cellCount;++i) {
            double absorb,back,out;
            get(absorb); get(back); get(out);
            if(!(absorb>=0. && absorb<=1. && back>=0. && back<=10000. && out>=0. && out<=10000.)) return false;
        }
        if(format>=8) for(auto& c:s.world.climate.cells) profile(c,get);
    } else {
        // Do not retroactively crater an imported landscape.
        history.start=history.impacts;
        history.escaped=0;
    }
    if(format<8) for(auto& c:s.world.climate.cells) {
        if(!c.validBase()) return false;
        c.stratify();
    }
    std::vector<std::array<double,2>> oldCaves;
    if(format>=12) {
        for(auto& state:s.world.climate.caves) interior(state,get);
    } else if(format>=9) {
        oldCaves.resize(caveCount);
        for(auto& pair:oldCaves) {
            get(pair[0]); get(pair[1]);
            if(!(pair[0]>=70. && pair[0]<500. && pair[1]>=0. && pair[1]<1.e7)) return false;
        }
    }
    if(format>=10) {
        for(auto& c:s.world.climate.cells) depths(c,get);
    } else if(format>=3) {
        for(int i=0;i<cellCount;++i) {
            auto& c=s.world.climate.cells[i];
            if(!c.validBase()) return false;
            c.medium(grid()[i].inertia).seed(c.subsurface,c.core,c.subsurface.at(soil::tenCm));
        }
    }
    if(format>=11) {
        for(auto& c:s.world.climate.cells) geology(c,get);
    } else if(format>=3) {
        // A pre-geology save has no buried inventory. Bootstrap once,
        // keeping all stored thermal nodes and surface reservoirs intact.
        for(auto& c:s.world.climate.cells) c.strata.stone=c.ground;
    }
    if(format<13) {
        for(auto& c:s.world.climate.cells) {
            if(!c.validBase()) return false;
            // Retain the original inventories and independent validation of
            // layer totals. Only the definition of the mean has changed.
            double heat=0.;
            for(const auto& l:c.layers) heat+=l.heat();
            c.air=heat/(Mixture(c.gas).capacity+c.haze*soil::waterCp);
        }
    }
    if(format>=3 && format<12) {
        // Old cave frost is conserved in kg despite the new wall areas.
        // Debit the atmosphere for the newly resolved interior gas once.
        if(!s.world.climate.archive.valid(s.world.seconds())) return false;
    for(const auto& c:s.world.climate.cells) {
        if(!c.valid() || !c.stones.valid() || !c.frost.valid() || !(c.boundT>0. && std::isfinite(c.boundT))) return false;
        bool ok=true;
        fluxes(c.meter,[&](double v){ ok=ok && std::isfinite(v); });
        const auto& m=c.meter;
        if(!ok || m.seconds<0. || m.solar<0. || m.reflected<0. || m.reflected>m.solar ||
           m.occulted<0. || m.outgoing<0. || m.escape<0. || m.deposit<0. || m.sublime<0. ||
           m.dryIn<0. || m.dryOut<0.) return false;
    }
        s.world.climate.initCaves(oldCaves);
    }
    auto& climate=s.world.climate;
    if(format<14) {
        // Preserve the heat and frost of each formerly uniform slab.
        for(auto& state:climate.caves) for(auto& z:state.zone)
            for(auto& part:z.skin) part.uniform(part.t);
    }
    if(format>=13) {
        material(climate,get);
        auto& a=climate.archive;
        const int fields=format<15 ? stats::LegacyFields : stats::Fields;
        if(!getSeries(a.recent,get,fields) || !getSeries(a.annual,get,fields) || !getSeries(a.longTerm,get,fields)) return false;
    } else {
        for(auto& c:climate.cells) {
            if(!c.valid()) return false;
            c.boundT=c.ground;
            c.stones.seed(c.strata.stone);
            thermal::initIce(c);
        }
        for(auto& state:climate.caves) for(auto& z:state.zone) z.stones.seed(z.skin[cave::Floor].t);
        climate.log(s.world.seconds(),true);
    }
    if(format>=14) walls(climate,get);
    if(format>=15) phases(climate,get);
    else for(auto& c:climate.cells) {
        c.glacierT=c.frost.water.t[0];
        c.poolT=c.ground;
    }
    if(off!=data.size()-4 || !valid(s)) return false;
    dest=s;
    return true;
}
} // namespace storage
} // namespace mars
