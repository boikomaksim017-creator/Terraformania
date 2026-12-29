#pragma once
#ifdef _WIN32
#ifndef NOMINMAX
#define NOMINMAX
#endif
#include <windows.h>
#endif
#include "world.hpp"
#include <filesystem>
#include <fstream>
#include <string>
#include <vector>

namespace mars {
struct Save {
    World world;
    Camera camera;
    ScaleMode mode=ScaleMode::ruler;
};

namespace storage {
namespace fs=std::filesystem;
constexpr uint32_t version=1;
constexpr uint32_t magic=0x5352414d; // MARS, little endian
constexpr size_t bytes=6*sizeof(uint32_t)+sizeof(uint64_t)+(count+3)*sizeof(double);
inline uint32_t checksum(const std::vector<char>& data) {
    uint32_t h=2166136261u;
    for(size_t i=0;i<bytes-sizeof(uint32_t);++i)
        h=(h^static_cast<unsigned char>(data[i]))*16777619u;
    return h;
}
inline bool valid(const Save& s) {
    if(!(s.camera.x>=0 && s.camera.x<length &&
         s.camera.span>=Camera::minSpan && s.camera.span<=radius*1000. &&
         s.camera.shift>=-.51 && s.camera.shift<=.40) ||
       s.mode<ScaleMode::ruler || s.mode>ScaleMode::hidden || s.world.ticks>1000000000000ULL) return false;
    for(double t:s.world.kelvin) if(!(t>=0 && t<=1000)) return false;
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
    for(double k:s.world.kelvin) put(k);
    if(data.size()!=bytes-4) return false;
    put(checksum(data));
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
    std::ifstream in(path,std::ios::binary);
    std::vector<char> data(bytes);
    if(!in.read(data.data(),std::streamsize(bytes)) || in.peek()!=std::char_traits<char>::eof()) return false;
    size_t off=0;
    auto get=[&](auto& v){
        memcpy(&v,data.data()+off,sizeof(v));
        off+=sizeof(v);
    };
    uint32_t tag,format,n,mode,paused,hash;
    get(tag); get(format); get(n); get(mode); get(paused);
    if(tag!=magic || format!=version || n!=count || mode>2 || paused>1) return false;
    Save s;
    s.world.paused=paused!=0;
    s.mode=ScaleMode(mode);
    get(s.world.ticks); get(s.camera.x); get(s.camera.span); get(s.camera.shift);
    for(double& k:s.world.kelvin) get(k);
    get(hash);
    if(hash!=checksum(data) || !valid(s)) return false;
    dest=s;
    return true;
}
} // namespace storage
} // namespace mars
