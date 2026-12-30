#include "resources.hpp"
#include "../sim/planet/grid.hpp"
#include <cstdio>
#include <cstring>
#ifdef _WIN32
#ifndef NOMINMAX
#define NOMINMAX
#endif
#include <windows.h>
#endif

namespace mars {
namespace {
bool readResource(Dataset id,void* dest,size_t bytes) {
#ifdef _WIN32
    auto resource=FindResourceW(nullptr,MAKEINTRESOURCEW(int(id)),MAKEINTRESOURCEW(10));
    if(!resource || SizeofResource(nullptr,resource)!=bytes) return false;
    const auto* source=LockResource(LoadResource(nullptr,resource));
    if(!source) return false;
    std::memcpy(dest,source,bytes);
    return true;
#else
    const char* path=nullptr;
    switch(id) {
        case Dataset::mola: path="src/mola.bin"; break;
        case Dataset::polar: path="src/polar.bin"; break;
        case Dataset::inertia: path="src/inertia.bin"; break;
        case Dataset::spectra: path="src/spectra.bin"; break;
    }
    if(!path) return false;
    auto* f=std::fopen(path,"rb");
    if(!f) return false;
    const bool ok=std::fread(dest,1,bytes,f)==bytes && std::fgetc(f)==EOF && !std::ferror(f);
    std::fclose(f);
    return ok;
#endif
}
} // namespace
bool loadPlanet() { return initializePlanet(readResource); }
} // namespace mars
