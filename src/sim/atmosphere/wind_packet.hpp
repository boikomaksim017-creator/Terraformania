#pragma once
#include "air.hpp"

namespace mars::wind {
// Element n-1 carries the two logarithmic pressure ratios per layer in v.
// Each earlier element holds one column after surface friction, before the
// zonal solve. No mutable reservoirs are held by the device.
struct Input {
    double base,cosine,sine;
    double thermal[layerCount]; // R*T/M in J/kg
    Wind v[layerCount];
};
struct Result {
    double phi[layerCount]; // geopotential at each layer centre, J/kg
    Wind v[layerCount];
};
static_assert(layerCount==8 && sizeof(Input)==216 && sizeof(Result)==192);
} // namespace mars::wind
