#pragma once
#include "../../sim/water/saturation.hpp"

namespace mars::cuda {
// One thread per layer. Remapping is complete and no phase has changed
// since the temperature was packed. Device and CPU use the same FP64 law.
MARS_KERNEL(mars_equilibrium)(MARS_INDEX const double* temperatures,double* saturation,unsigned n) {
    MARS_THREAD;
    if(id<n) saturation[id]=water::sat(temperatures[id]);
}
} // namespace mars::cuda
