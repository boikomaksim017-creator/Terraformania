#pragma once
#ifndef __CUDACC_RTC__
#include "../../sim/step/co2.hpp"
#include <cstddef>
#include <cstring>
#endif

namespace mars::cuda {
// The first sweep already left both spectra on the device. Send only
// the two spans of co2::Input that the surface solver has prepared.
struct Compact {
    float gas,mass,moles,endpoint;
    float dt,slope,radiating,forcing;
    float surface,vapour,kgPerPa,cover;
    float frost,sheet,fraction,bound;
    float extraIR,conduct,reference;
    unsigned search;
    float offset[8],link[8],capacity[8];
};
static_assert(sizeof(Compact)==176);

#ifndef __CUDACC_RTC__
inline void pack(const co2::Input& in,Compact& out) {
    constexpr auto first=offsetof(co2::Input,beam);
    constexpr auto start=offsetof(co2::Input,offset);
    constexpr auto size=offsetof(co2::Input,absorb)-start;
    static_assert(first==offsetof(Compact,offset) && first+size==sizeof(Compact));
    auto* dst=reinterpret_cast<unsigned char*>(&out);
    const auto* src=reinterpret_cast<const unsigned char*>(&in);
    std::memcpy(dst,src,first);
    std::memcpy(dst+first,src+start,size);
}
#endif
} // namespace mars::cuda
