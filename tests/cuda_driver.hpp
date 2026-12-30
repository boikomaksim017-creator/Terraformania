#pragma once
#include "../src/compute/cuda/pipeline.hpp"
#include "../src/compute/cuda/kernels.cu"
#include <cassert>
#include <cstring>
#include <memory>
#include <optional>
#include <vector>

namespace mars::cuda {
// Exercise the production pipeline, argument order and resident allocations
// on machines without a CUDA driver. No simulated time is reported.
struct HostDriver {
    using Ptr=void*;
    bool noMemory=false,reject=false;
    std::optional<Kernel> fail;
    struct Context {
        explicit Context(HostDriver&) noexcept {}
        bool close() noexcept { return true; }
        explicit operator bool() const noexcept { return true; }
    };
    co2::Status open() noexcept { return co2::Status::ready; }
    bool allocate(Ptr& dest,size_t size) noexcept {
        if(noMemory) return false;
        try {
            buffers.push_back({std::unique_ptr<unsigned char[]>(new unsigned char[size]),size});
        } catch(const std::bad_alloc&) { return false; }
        dest=buffers.back().data.get();
        return true;
    }
    bool upload(Ptr dest,const void* src,size_t size) noexcept {
        assert(src && fits(dest,size));
        std::memcpy(dest,src,size);
        return true;
    }
    bool download(void* dest,Ptr src,size_t size) noexcept {
        assert(dest && fits(src,size));
        std::memcpy(dest,src,size);
        return true;
    }
    bool wait(float& ms) noexcept { ms=-1.f; return true; }
    bool launch(Kernel op,unsigned n,void** args) noexcept {
        if(fail==op) return false;
        assert(args && n);
        constexpr unsigned planck=ir::planckSize*ir::bands;
        // The extra thread tests the tail guard even with an aligned grid.
        auto run=[&](auto kernel,auto*... p) {
            assert(*static_cast<const unsigned*>(args[sizeof...(p)])==n);
            for(unsigned id=0;id<=n;++id) kernel(id,p...,n);
        };
        switch(op) {
        case Kernel::down:
            run(mars_down,view<spectral::Input>(args[0],n),
                *static_cast<Ptr const*>(args[1]) ? view<spectral::Trace>(args[1],n) : nullptr,
                view<down::Input>(args[2],n),view<down::Result>(args[3],n),view<spectral::Tables>(args[4]),
                view<float>(args[5],planck),view<down::Constants>(args[6]));
            break;
        case Kernel::columns: {
            auto* out=view<co2::Result>(args[1],n);
            run(mars_columns,view<Compact>(args[0],n),out,view<down::Input>(args[2],n),
                view<down::Result>(args[3],n),view<float>(args[4],planck),view<co2::Constants>(args[5]));
            if(reject) for(unsigned i=0;i<n;++i) out[i].outgoing=-1.f;
            break;
        }
        case Kernel::thermal:
            run(mars_thermal,view<thermalgpu::Input>(args[0],n),view<thermalgpu::Result>(args[1],n),
                view<thermalgpu::Constants>(args[2]));
            break;
        case Kernel::horizontal:
            run(mars_horizontal,view<horizontal::Input>(args[0],n),view<horizontal::Result>(args[1],n));
            break;
        case Kernel::equilibrium:
            run(mars_equilibrium,view<double>(args[0],n),view<double>(args[1],n));
            break;
        }
        return true;
    }
private:
    struct Buffer { std::unique_ptr<unsigned char[]> data; size_t bytes; };
    std::vector<Buffer> buffers;
    bool fits(Ptr p,size_t bytes) const noexcept {
        for(const auto& b:buffers) if(b.data.get()==p) return bytes<=b.bytes;
        return false;
    }
    template<class T> T* view(void* arg,size_t count=1) const noexcept {
        Ptr p=*static_cast<Ptr const*>(arg);
        assert(fits(p,sizeof(T)*count));
        return static_cast<T*>(p);
    }
};
} // namespace mars::cuda
