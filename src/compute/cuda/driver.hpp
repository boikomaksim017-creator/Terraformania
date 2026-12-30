#pragma once
#ifndef NOMINMAX
#define NOMINMAX
#endif
#include <windows.h>
#include "pipeline.hpp"

namespace mars::cuda {
// x64 CUDA Driver API. Resolve only the versioned entry points used here.
// The compiler is a build dependency, the installed display driver loads PTX.
class Driver {
    using Status=co2::Status;
    using Handle=void*;
    HMODULE library=nullptr;
    Handle context=nullptr,module=nullptr,begin=nullptr,end=nullptr;
    static constexpr const char* names[]={
        "mars_down","mars_columns","mars_thermal","mars_horizontal","mars_equilibrium"
    };
    Handle functions[sizeof(names)/sizeof(*names)]{};
    template<class... Args> using Fn=int (WINAPI*)(Args...);
    Fn<unsigned> cuInit{};
    Fn<int*> cuDeviceGetCount{},cuDriverGetVersion{};
    Fn<int*,int> cuDeviceGet{};
    Fn<int*,int,int> cuDeviceGetAttribute{};
    Fn<char*,int,int> cuDeviceGetName{};
    Fn<Handle*,unsigned,int> cuCtxCreate_v2{};
    Fn<Handle> cuCtxDestroy_v2{},cuCtxPushCurrent_v2{},cuEventSynchronize{};
    Fn<Handle*> cuCtxPopCurrent_v2{};
    Fn<Handle*,const void*> cuModuleLoadData{};
    Fn<Handle*,Handle,const char*> cuModuleGetFunction{};
    Fn<Handle*,unsigned> cuEventCreate{};
    Fn<Handle,Handle> cuEventRecord{};
    Fn<float*,Handle,Handle> cuEventElapsedTime{};
    Fn<uint64_t*,size_t> cuMemAlloc_v2{};
    Fn<uint64_t,const void*,size_t> cuMemcpyHtoD_v2{};
    Fn<void*,uint64_t,size_t> cuMemcpyDtoH_v2{};
    Fn<Handle,unsigned,unsigned,unsigned,unsigned,unsigned,unsigned,unsigned,Handle,void**,void**> cuLaunchKernel{};

    template<class T> bool bind(T& fn,const char* name) noexcept {
        const auto address=GetProcAddress(library,name);
        static_assert(sizeof(fn)==sizeof(address));
        std::memcpy(&fn,&address,sizeof(fn));
        if(!fn) operation=name;
        return fn!=nullptr;
    }
    bool resolve() noexcept {
#define MARS_BIND(fn) bind(fn,#fn)
        return MARS_BIND(cuInit) && MARS_BIND(cuDriverGetVersion) && MARS_BIND(cuDeviceGetCount) &&
            MARS_BIND(cuDeviceGet) && MARS_BIND(cuDeviceGetAttribute) && MARS_BIND(cuDeviceGetName) &&
            MARS_BIND(cuCtxCreate_v2) && MARS_BIND(cuCtxDestroy_v2) && MARS_BIND(cuCtxPushCurrent_v2) &&
            MARS_BIND(cuCtxPopCurrent_v2) && MARS_BIND(cuModuleLoadData) && MARS_BIND(cuModuleGetFunction) &&
            MARS_BIND(cuEventCreate) && MARS_BIND(cuEventRecord) && MARS_BIND(cuEventSynchronize) &&
            MARS_BIND(cuEventElapsedTime) && MARS_BIND(cuMemAlloc_v2) && MARS_BIND(cuMemcpyHtoD_v2) &&
            MARS_BIND(cuMemcpyDtoH_v2) && MARS_BIND(cuLaunchKernel);
#undef MARS_BIND
    }
    bool check(int code,const char* where) noexcept {
        if(code) { error=code; operation=where; }
        return code==0;
    }
    Status prepare(const void* ptx) noexcept {
        if(!check(cuModuleLoadData(&module,ptx),"cuModuleLoadData")) return Status::shader;
        for(unsigned i=0;i<sizeof(names)/sizeof(*names);++i)
            if(!check(cuModuleGetFunction(&functions[i],module,names[i]),names[i])) return Status::shader;
        if(!check(cuEventCreate(&begin,0),"cuEventCreate") ||
           !check(cuEventCreate(&end,0),"cuEventCreate")) return Status::device;
        return Status::ready;
    }
public:
    using Ptr=uint64_t;
    static_assert(sizeof(void*)==sizeof(Ptr));
    char adapter[256]{};
    int version=0,capability=0,error=0;
    const char* operation="PTX";
    Driver()=default;
    Driver(const Driver&)=delete;
    Driver& operator=(const Driver&)=delete;
    ~Driver() {
        // The private context owns the module, events and all allocations,
        // including a partially allocated set if initialization failed.
        if(context) cuCtxDestroy_v2(context);
        if(library) FreeLibrary(library);
    }
    // A worker or the offscreen benchmark may run on a different thread
    // from initialization. Leave the caller's context stack intact.
    struct Context {
        Driver& driver;
        bool active;
        explicit Context(Driver& d):driver(d),
            active(d.context && d.check(d.cuCtxPushCurrent_v2(d.context),"cuCtxPushCurrent")) {}
        Context(const Context&)=delete;
        bool close() noexcept {
            if(!active) return true;
            active=false;
            Handle old=nullptr;
            return driver.check(driver.cuCtxPopCurrent_v2(&old),"cuCtxPopCurrent") && old==driver.context;
        }
        ~Context() { close(); }
        explicit operator bool() const noexcept { return active; }
    };
    Status open() noexcept {
        if(library) return Status::invalid;
        const auto res=FindResourceW(nullptr,MAKEINTRESOURCEW(109),MAKEINTRESOURCEW(10));
        const auto bytes=res ? SizeofResource(nullptr,res) : 0;
        const auto data=bytes ? LoadResource(nullptr,res) : nullptr;
        const auto* ptx=data ? static_cast<const char*>(LockResource(data)) : nullptr;
        if(!ptx || ptx[bytes-1]!='\0') return Status::shader;
        operation="nvcuda.dll";
        library=LoadLibraryExW(L"nvcuda.dll",nullptr,LOAD_LIBRARY_SEARCH_SYSTEM32);
        if(!library || !resolve()) return Status::unavailable;
        int count=0,selected=-1;
        if(!check(cuInit(0),"cuInit") || !check(cuDriverGetVersion(&version),"cuDriverGetVersion") ||
           !check(cuDeviceGetCount(&count),"cuDeviceGetCount")) return Status::unavailable;
        for(int ordinal=0;ordinal<count;++ordinal) {
            int id,major,minor;
            // CU_DEVICE_ATTRIBUTE_COMPUTE_CAPABILITY_MAJOR/MINOR.
            if(cuDeviceGet(&id,ordinal) || cuDeviceGetAttribute(&major,75,id) ||
               cuDeviceGetAttribute(&minor,76,id)) continue;
            const int cc=major*10+minor;
            if(cc>capability) { selected=id; capability=cc; }
        }
        operation="compute_75";
        if(selected<0 || !check(cuDeviceGetName(adapter,sizeof(adapter),selected),"cuDeviceGetName") ||
           capability<75) return Status::unavailable;
        if(!check(cuCtxCreate_v2(&context,0,selected),"cuCtxCreate")) return Status::device;
        const auto s=prepare(ptx);
        Handle old=nullptr;
        if(!check(cuCtxPopCurrent_v2(&old),"cuCtxPopCurrent")) return Status::device;
        return s;
    }
    bool allocate(Ptr& p,size_t bytes) noexcept {
        return check(cuMemAlloc_v2(&p,bytes),"cuMemAlloc");
    }
    bool upload(Ptr p,const void* source,size_t bytes) noexcept {
        return check(cuMemcpyHtoD_v2(p,source,bytes),"cuMemcpyHtoD");
    }
    bool download(void* dest,Ptr p,size_t bytes) noexcept {
        return check(cuMemcpyDtoH_v2(dest,p,bytes),"cuMemcpyDtoH");
    }
    bool launch(Kernel op,unsigned n,void** args) noexcept {
        const auto i=unsigned(op);
        constexpr unsigned width=128;
        return check(cuEventRecord(begin,nullptr),"cuEventRecord") &&
            check(cuLaunchKernel(functions[i],(n+width-1)/width,1,1,width,1,1,0,nullptr,args,nullptr),names[i]) &&
            check(cuEventRecord(end,nullptr),"cuEventRecord");
    }
    bool wait(float& ms) noexcept {
        return check(cuEventSynchronize(end),"cuEventSynchronize") &&
            check(cuEventElapsedTime(&ms,begin,end),"cuEventElapsedTime");
    }
};
using Device=Pipeline<Driver>;
} // namespace mars::cuda
