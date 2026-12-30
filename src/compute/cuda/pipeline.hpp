#pragma once
#include "compact.hpp"
#include "../../sim/planet/grid.hpp"
#include "../../sim/step/spectral.hpp"
#include "../../sim/step/thermal_gpu.hpp"
#include "../../sim/step/horizontal.hpp"
#include <algorithm>
#include <chrono>
#include <memory>

namespace mars::cuda {
enum class Kernel { down, columns, thermal, horizontal, equilibrium };

// One queue per simulation. In tests only, Driver can execute these exact
// argument lists on the host. No driver types cross the simulation boundary.
template<class Driver> class Pipeline final : public co2::Backend {
    using Status=co2::Status;
    using Times=co2::Times;
    using Clock=std::chrono::steady_clock;
    using Ptr=typename Driver::Ptr;
    using Context=typename Driver::Context;
    static constexpr unsigned batch=cellCount<4*co2::tileCapacity ? cellCount : 4*co2::tileCapacity;
    Ptr table{},planck{},downK{},columnK{},thermalK{};
    Ptr input{},output{},optics{},sky{},traces{};
    std::unique_ptr<Compact[]> packed;
    down::Result* pending=nullptr;
    unsigned rows=0;
    bool initialized=false;
    static double elapsed(Clock::time_point t) {
        return std::chrono::duration<double,std::milli>(Clock::now()-t).count();
    }
    bool reserve(Ptr& p,size_t bytes) {
        if(!driver.allocate(p,bytes)) return false;
        bufferBytes+=bytes;
        return true;
    }
    template<class T> bool constant(Ptr& p,const T& data) {
        return reserve(p,sizeof(T)) && driver.upload(p,&data,sizeof(T));
    }
    template<class... Args> Status submit(Kernel kernel,unsigned threads,Times& t,
                                         const void* src,size_t bytes,Args... args) noexcept {
        if(!initialized || !threads || pending || bytes>batch*inStride) return Status::invalid;
        Context current(driver);
        if(!current) return Status::device;
        const auto start=Clock::now();
        if(!driver.upload(input,src,bytes)) return Status::device;
        t.bytes+=bytes;
        t.upload+=elapsed(start);
        void* params[]={&input,&args...,&threads};
        if(!driver.launch(kernel,threads,params)) return Status::device;
        ++t.passes;
        return current.close() ? Status::ready : Status::device;
    }
    Status receive(void* dest,size_t bytes,Times& t) noexcept {
        Context current(driver);
        if(!current) return Status::device;
        auto start=Clock::now();
        float ms=-1.f;
        if(!driver.wait(ms)) return Status::device;
        t.wait+=elapsed(start);
        if(ms>=0.f) t.compute=(std::max)(0.,t.compute)+ms;
        start=Clock::now();
        if(!driver.download(dest,pending ? sky : output,bytes)) return Status::device;
        t.download+=bytes;
        t.read+=elapsed(start);
        return current.close() ? Status::ready : Status::device;
    }
    // A single pair of temporary buffers serves all kernels. Only optical
    // coefficients and the downward result live through multiple launches.
    static constexpr size_t inStride=(std::max)({sizeof(spectral::Input),sizeof(Compact),
        sizeof(thermalgpu::Input),sizeof(horizontal::Input),layerCount*sizeof(double)});
    static constexpr size_t outStride=(std::max)({sizeof(co2::Result),sizeof(thermalgpu::Result),
        sizeof(horizontal::Result),layerCount*sizeof(double)});
public:
    Driver driver;
    size_t bufferBytes=0;
    static constexpr size_t mirrorBytes=batch*sizeof(Compact)+sizeof(spectral::Tables);
    unsigned capacity() const noexcept override { return batch; }
    bool pipeline() const noexcept override { return true; }
    bool resident() const noexcept override { return true; }
    bool spectraOnDevice() const noexcept override { return true; }
    bool saturationOnDevice() const noexcept override { return true; }
    Status init() {
        const auto state=driver.open();
        if(state!=Status::ready) return state;
        Context current(driver);
        if(!current) return Status::device;
        packed.reset(new(std::nothrow) Compact[batch]);
        float weights[ir::planckSize*ir::bands];
        for(int i=0;i<ir::planckSize;++i)
            for(int j=0;j<ir::bands;++j) weights[i*ir::bands+j]=float(ir::tables().planck[i][j]);
        if(!packed || !reserve(input,batch*inStride) || !reserve(output,batch*outStride) ||
           !reserve(traces,batch*sizeof(spectral::Trace)) ||
           !reserve(optics,batch*sizeof(down::Input)) || !reserve(sky,batch*sizeof(down::Result)) ||
           !constant(table,spectral::tables()) || !constant(planck,weights) ||
           !constant(downK,down::constants(batch)) || !constant(columnK,co2::constants(batch)) ||
           !constant(thermalK,thermalgpu::constants(batch))) return Status::memory;
        if(!current.close()) return Status::device;
        initialized=true;
        return Status::ready;
    }
    Status beginSpectral(const spectral::Input* in,const spectral::Trace* extra,
                         down::Result* out,unsigned n,Times& t) noexcept override {
        if(!initialized || pending || !n || n>batch || !in || !out) return Status::invalid;
        if(extra) {
            Context current(driver);
            const auto start=Clock::now();
            if(!current || !driver.upload(traces,extra,n*sizeof(*extra))) return Status::device;
            if(!current.close()) return Status::device;
            t.bytes+=n*sizeof(*extra);
            t.upload+=elapsed(start);
        } else t.skipped+=n*sizeof(*extra);
        const auto s=submit(Kernel::down,n,t,in,n*sizeof(*in),extra ? traces : Ptr{},optics,sky,table,planck,downK);
        if(s==Status::ready) { pending=out; rows=n; }
        return s;
    }
    Status endDown(Times& t) noexcept override {
        if(!pending) return Status::invalid;
        const auto s=receive(pending,rows*sizeof(*pending),t);
        pending=nullptr;
        if(s!=Status::ready) rows=0;
        return s;
    }
    Status thermal(const thermalgpu::Input* in,thermalgpu::Result* out,unsigned n,Times& t) noexcept override {
        if(!in || !out || n!=rows) return Status::invalid;
        const auto s=submit(Kernel::thermal,n,t,in,n*sizeof(*in),output,thermalK);
        return s==Status::ready ? receive(out,n*sizeof(*out),t) : s;
    }
    Status columns(const co2::Input* in,co2::Result* out,unsigned n,Times& t) noexcept override {
        if(!in || !out || !n || n!=rows || pending) return Status::invalid;
        rows=0;
        const auto start=Clock::now();
        for(unsigned j=0;j<n;++j) pack(in[j],packed[j]);
        t.upload+=elapsed(start);
        const auto s=submit(Kernel::columns,n,t,packed.get(),n*sizeof(Compact),output,optics,sky,planck,columnK);
        if(s!=Status::ready) return s;
        t.skipped+=n*(sizeof(*in)-sizeof(Compact));
        return receive(out,n*sizeof(*out),t);
    }
    Status horizontal(const horizontal::Input* in,horizontal::Result* out,unsigned n,Times& t) noexcept override {
        if(!in || !out || n>batch) return Status::invalid;
        const auto s=submit(Kernel::horizontal,n,t,in,n*sizeof(*in),output);
        return s==Status::ready ? receive(out,n*sizeof(*out),t) : s;
    }
    Status equilibrium(const double* in,double* out,unsigned n,Times& t) noexcept override {
        if(!in || !out || n>batch) return Status::invalid;
        const auto bytes=n*layerCount*sizeof(double);
        const auto s=submit(Kernel::equilibrium,n*layerCount,t,in,bytes,output);
        return s==Status::ready ? receive(out,bytes,t) : s;
    }
    Status dispatch(const co2::Input*,co2::Result*,unsigned,Times&) noexcept override {
        return Status::unavailable; // Standalone proposals do not own a resident spectrum.
    }
};
} // namespace mars::cuda
