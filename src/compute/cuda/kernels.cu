#ifndef MARS_CUDA_KERNELS
#define MARS_CUDA_KERNELS
#include "compact.hpp"
#include "wire.cuh"
#include "optics.cuh"

// NVRTC compiles this file as device C++17. Tests call the same entry
// points as scalar functions with an explicit thread index and host data.
#ifdef __CUDACC_RTC__
#define MARS_KERNEL(name) extern "C" __global__ void name
#define MARS_INDEX
#define MARS_THREAD const unsigned id=blockIdx.x*blockDim.x+threadIdx.x
#else
#define MARS_KERNEL(name) inline void name
#define MARS_INDEX unsigned id,
#define MARS_THREAD
#endif

namespace mars::cuda::detail {
using uint=unsigned;
inline float min(float a,float b) { return b<a ? b : a; }
inline float max(float a,float b) { return a<b ? b : a; }
inline float clamp(float a,float lo,float hi) { return max(lo,min(a,hi)); }
inline float abs(float a) { return fabsf(a); }
inline float exp(float a) { return expf(a); }
inline float log(float a) { return logf(a); }
inline float sqrt(float a) { return sqrtf(a); }

// Reuse the scalar equations compiled into the DirectCompute shaders.
// Their HLSL-only resource bindings are replaced by typed packet views.
#define CYCLE
#define EACH
#define ARG const Input&
struct Down : down::Constants {
    using Input=down::Input;
    using Result=down::Result;
    const Input* inputs;
    const float* planck;
    float weight(uint j) const { return planck[j]; }
#include "../d3d11/downward.hlsl"
};
struct Surface : co2::Constants {
    using Input=Compact;
    using Result=co2::Result;
    using DownInput=down::Input;
    using DownResult=down::Result;
    const Input* inputs;
    const DownInput* downInputs;
    const DownResult* downResults;
    const float* planck;
    float weight(uint j) const { return planck[j]; }
#define RESIDENT
#include "../d3d11/column.hlsl"
#undef RESIDENT
};
struct Heat {
    using Input=thermalgpu::Input;
    using Result=thermalgpu::Result;
    using float4=thermalgpu::Quad;
    const Input* inputs;
    // Keep the 96 geometry rows shared, not in per-thread local memory.
    const thermalgpu::Constants& k;
    const float4 *faces=k.faces,*node=k.node,*material=k.material,*shape=k.shape,*edges=k.edges;
    float gravity=k.gravity,sigma=k.sigma,emissivity=k.emissivity;
    float iceDensity=k.iceDensity,iceCp=k.iceCp,dryCv=k.dryCv,waterCp=k.waterCp;
    float triple=k.triple,tripleP=k.tripleP,fusion=k.fusion,sublimation=k.sublimation;
    float coldLimit=k.coldLimit,critical=k.critical,criticalP=k.criticalP,extra=k.extra;
    float iceA=k.iceA,iceB=k.iceB,iceC=k.iceC,iceD=k.iceD;
    float gasConstant=k.gasConstant,shear=k.shear,mixingSlope=k.mixingSlope,mixingLimit=k.mixingLimit;
#include "../d3d11/thermal.hlsl"
};
#undef ARG
#undef EACH
#undef CYCLE
struct Transport {
    using Input=horizontal::Input;
    using Result=horizontal::Result;
    const Input* inputs;
#define UNROLL_LAYERS
#include "../d3d11/horizontal.hlsl"
#undef UNROLL_LAYERS
};
} // namespace mars::cuda::detail

namespace mars::cuda {
MARS_KERNEL(mars_down)(MARS_INDEX const spectral::Input* in,const spectral::Trace* extra,down::Input* optics,down::Result* out,
                       const spectral::Tables* tables,const float* planck,const down::Constants* k,unsigned n) {
    MARS_THREAD;
    if(id>=n) return;
    down::Input layer;
    spectral::absorption(in[id],extra ? extra+id : nullptr,*tables,layer);
    out[id]=detail::Down{*k,&layer,planck}.downwardStep(0);
    optics[id]=layer;
}
MARS_KERNEL(mars_columns)(MARS_INDEX const Compact* in,co2::Result* out,const down::Input* optics,
                          const down::Result* sky,const float* planck,const co2::Constants* k,unsigned n) {
    MARS_THREAD;
    if(id<n) out[id]=detail::Surface{*k,in,optics,sky,planck}.columnStep(id);
}
MARS_KERNEL(mars_thermal)(MARS_INDEX const thermalgpu::Input* in,thermalgpu::Result* out,
                          const thermalgpu::Constants* k,unsigned n) {
    MARS_THREAD;
    if(id<n) out[id]=detail::Heat{in,*k}.thermalStep(id);
}
MARS_KERNEL(mars_horizontal)(MARS_INDEX const horizontal::Input* in,horizontal::Result* out,unsigned n) {
    MARS_THREAD;
    if(id<n) out[id]=detail::Transport{in}.horizontalStep(id);
}
} // namespace mars::cuda

#include "equilibrium.cuh"
#undef MARS_THREAD
#undef MARS_INDEX
#undef MARS_KERNEL
#endif
