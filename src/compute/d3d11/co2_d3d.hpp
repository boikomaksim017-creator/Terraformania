#pragma once
#ifdef _WIN32
#ifndef NOMINMAX
#define NOMINMAX
#endif
#include <windows.h>
#endif
#include "../../sim/planet/grid.hpp"
#include "../../sim/step/co2.hpp"
#include "../../sim/step/downward.hpp"
#include "../../sim/step/thermal_gpu.hpp"
#include "../../sim/step/horizontal.hpp"
#include <d3d11.h>
#include <d3dcompiler.h>
#include <wrl/client.h>
#include <chrono>
#include <cstddef>
#include <cstdio>
#include <cstring>
#include <cwchar>
#include <memory>
#include <new>

namespace mars::co2 {
using Microsoft::WRL::ComPtr;

// A separate compute context. Never touch the renderer or the swap chain.
class DirectCompute final : public Backend {
    using Clock=std::chrono::steady_clock;
    static double elapsed(Clock::time_point startedAt) {
        return std::chrono::duration<double,std::milli>(Clock::now()-startedAt).count();
    }
    // Copy only the two spans of Input that precede beam and absorb.
    // In resident mode the caller need not initialize those spectra.
    struct Compact {
        unsigned char surface[offsetof(Input,beam)];
        unsigned char transport[offsetof(Input,absorb)-offsetof(Input,offset)];
    };
    static_assert(sizeof(Compact)==176);
    template<class In,class Out,class Args> struct Stage {
        static constexpr unsigned mirrorSize=tileCapacity*sizeof(In);
        static constexpr unsigned bytes=sizeof(Args)+tileCapacity*(sizeof(In)+2*sizeof(Out));
        ComPtr<ID3D11ComputeShader> shader;
        ComPtr<ID3D11Buffer> arguments,input,output,staging;
        ComPtr<ID3D11ShaderResourceView> source,readable;
        ComPtr<ID3D11UnorderedAccessView> dest;
        // Exact CPU mirror of initialized rows on this device. The tail
        // survives a shorter tile and can be compared again on a long one.
        std::unique_ptr<In[]> mirror;
        unsigned initialized=0;
        Args previous{};
    };
    Stage<down::Input,down::Result,down::Constants> downward;
    Stage<thermalgpu::Input,thermalgpu::Result,thermalgpu::Constants> heat;
    Stage<Compact,Result,Constants> upward;
    Stage<horizontal::Input,horizontal::Result,horizontal::Constants> transport;
    Stage<Input,Result,Constants> full; // standalone dispatch without a preceding downward pass
    std::unique_ptr<Compact[]> packed;
    ComPtr<ID3D11Device> device;
    ComPtr<ID3D11DeviceContext> ctx;
    struct Count { UINT columns,padding[3]; };
    Count thermalCount{};
    ComPtr<ID3D11Buffer> planck,thermalSize;
    ComPtr<ID3D11ShaderResourceView> weights;
    ComPtr<ID3D11Query> disjoint,first,last;
    bool timing=false,initialized=false;
    down::Result* pending=nullptr;
    unsigned submitted=0,available=0;

    HRESULT buffer(UINT bytes,UINT stride,UINT bind,ComPtr<ID3D11Buffer>& b) {
        D3D11_BUFFER_DESC desc{};
        desc.ByteWidth=bytes;
        desc.Usage=bind ? D3D11_USAGE_DEFAULT : D3D11_USAGE_STAGING;
        desc.BindFlags=bind;
        if(!bind) desc.CPUAccessFlags=D3D11_CPU_ACCESS_READ;
        if(stride) desc.MiscFlags=D3D11_RESOURCE_MISC_BUFFER_STRUCTURED;
        desc.StructureByteStride=stride;
        return device->CreateBuffer(&desc,nullptr,b.GetAddressOf());
    }
    bool query(D3D11_QUERY kind,ComPtr<ID3D11Query>& q) {
        D3D11_QUERY_DESC desc{kind,0};
        return SUCCEEDED(device->CreateQuery(&desc,q.GetAddressOf()));
    }
    template<class In,class Out,class Args>
    Status create(Stage<In,Out,Args>& stage,unsigned resource,const char* name,
                  bool compact=false,bool reusable=false) {
        static_assert(sizeof(Args)%16==0);
        ComPtr<ID3DBlob> code,errors;
        auto res=FindResourceW(nullptr,MAKEINTRESOURCEW(resource),MAKEINTRESOURCEW(10));
        if(!res) return Status::shader;
        const void* script=LockResource(LoadResource(nullptr,res));
        const D3D_SHADER_MACRO flags[]={{"RESIDENT","1"},{nullptr,nullptr}};
        if(!script || FAILED(D3DCompile(script,SizeofResource(nullptr,res),name,compact ? flags : nullptr,
                             nullptr,"main","cs_5_0",D3DCOMPILE_ENABLE_STRICTNESS|D3DCOMPILE_OPTIMIZATION_LEVEL3,
                             0,code.GetAddressOf(),errors.GetAddressOf()))) {
            if(errors) std::fwrite(errors->GetBufferPointer(),1,errors->GetBufferSize(),stderr);
            return Status::shader;
        }
        if(FAILED(device->CreateComputeShader(code->GetBufferPointer(),code->GetBufferSize(),
                                            nullptr,stage.shader.GetAddressOf()))) return Status::shader;
        stage.mirror.reset(new(std::nothrow) In[tileCapacity]);
        const UINT bind=D3D11_BIND_UNORDERED_ACCESS|(reusable ? D3D11_BIND_SHADER_RESOURCE : 0);
        if(!stage.mirror ||
           FAILED(buffer(sizeof(Args),0,D3D11_BIND_CONSTANT_BUFFER,stage.arguments)) ||
           FAILED(buffer(tileCapacity*sizeof(In),sizeof(In),D3D11_BIND_SHADER_RESOURCE,stage.input)) ||
           FAILED(buffer(tileCapacity*sizeof(Out),sizeof(Out),bind,stage.output)) ||
           FAILED(buffer(tileCapacity*sizeof(Out),0,0,stage.staging))) return Status::memory;
        D3D11_SHADER_RESOURCE_VIEW_DESC s{};
        s.ViewDimension=D3D11_SRV_DIMENSION_BUFFER;
        s.Buffer.NumElements=tileCapacity;
        D3D11_UNORDERED_ACCESS_VIEW_DESC u{};
        u.ViewDimension=D3D11_UAV_DIMENSION_BUFFER;
        u.Buffer.NumElements=tileCapacity;
        if(FAILED(device->CreateShaderResourceView(stage.input.Get(),&s,stage.source.GetAddressOf())) ||
           FAILED(device->CreateUnorderedAccessView(stage.output.Get(),&u,stage.dest.GetAddressOf())) ||
           (reusable && FAILED(device->CreateShaderResourceView(stage.output.Get(),&s,stage.readable.GetAddressOf()))))
            return Status::memory;
        return Status::ready;
    }

    template<class In,class Out,class Args>
    Status submit(Stage<In,Out,Args>& stage,const In* in,Out* out,unsigned n,Times& times,
                  const Args& args,bool compact=false) noexcept {
        if(!initialized || pending || !in || !out || !n || n>tileCapacity) return Status::unavailable;
        auto startedAt=Clock::now();
        if(!stage.initialized || std::memcmp(&args,&stage.previous,sizeof(args))) {
            ctx->UpdateSubresource(stage.arguments.Get(),0,nullptr,&args,0,0);
            stage.previous=args;
            times.bytes+=sizeof(args);
        } else times.skipped+=sizeof(args);
        // Upload contiguous changed spans, including any newly exposed tail.
        unsigned begin=0;
        constexpr UINT stride=sizeof(In);
        for(unsigned i=0;i<=n;++i) {
            if(i<n && (i>=stage.initialized || std::memcmp(in+i,stage.mirror.get()+i,stride))) continue;
            if(i>begin) {
                D3D11_BOX region{begin*stride,0,0,i*stride,1,1};
                ctx->UpdateSubresource(stage.input.Get(),0,&region,in+begin,0,0);
                std::memcpy(stage.mirror.get()+begin,in+begin,(i-begin)*stride);
                times.bytes+=(i-begin)*stride;
            }
            if(i<n) times.skipped+=stride;
            begin=i+1;
        }
        if(n>stage.initialized) stage.initialized=n;
        ctx->CSSetShader(stage.shader.Get(),nullptr,0);
        ctx->CSSetConstantBuffers(0,1,stage.arguments.GetAddressOf());
        ctx->CSSetShaderResources(0,1,stage.source.GetAddressOf());
        if(compact) {
            ID3D11ShaderResourceView* optical[]={downward.source.Get(),downward.readable.Get()};
            ctx->CSSetShaderResources(2,2,optical);
        }
        ctx->CSSetUnorderedAccessViews(0,1,stage.dest.GetAddressOf(),nullptr);
        times.upload+=elapsed(startedAt);
        if(timing) { ctx->Begin(disjoint.Get()); ctx->End(first.Get()); }
        ctx->Dispatch((n+63)/64,1,1);
        if(timing) { ctx->End(last.Get()); ctx->End(disjoint.Get()); }
        // Downward output switches between UAV and SRV on the same context.
        ID3D11UnorderedAccessView* nullDest=nullptr;
        ctx->CSSetUnorderedAccessViews(0,1,&nullDest,nullptr);
        if(compact) {
            ID3D11ShaderResourceView* nullViews[2]{};
            ctx->CSSetShaderResources(2,2,nullViews);
        }
        D3D11_BOX region{0,0,0,n*UINT(sizeof(Out)),1,1};
        ctx->CopySubresourceRegion(stage.staging.Get(),0,0,0,0,stage.output.Get(),0,&region);
        ++times.passes;
        return Status::ready;
    }
    template<class In,class Out,class Args>
    Status collect(Stage<In,Out,Args>& stage,Out* out,unsigned n,Times& times) noexcept {
        auto startedAt=Clock::now();
        D3D11_MAPPED_SUBRESOURCE read{};
        const HRESULT hr=ctx->Map(stage.staging.Get(),0,D3D11_MAP_READ,0,&read);
        times.wait+=elapsed(startedAt);
        if(FAILED(hr)) {
            times.compute=-1.;
            return hr==E_OUTOFMEMORY ? Status::memory : Status::device;
        }
        startedAt=Clock::now();
        std::memcpy(out,read.pData,n*sizeof(Out));
        ctx->Unmap(stage.staging.Get(),0);
        times.download+=n*sizeof(Out);
        times.read+=elapsed(startedAt);
        if(FAILED(device->GetDeviceRemovedReason())) {
            times.compute=-1.;
            return Status::device;
        }
        // Never report a partial GPU total when one query was disjoint,
        // unsupported or not yet available at the time of readback.
        if(timing && (times.passes==1 || times.compute>=0.)) {
            D3D11_QUERY_DATA_TIMESTAMP_DISJOINT clock{};
            UINT64 a=0,b=0;
            const UINT flags=D3D11_ASYNC_GETDATA_DONOTFLUSH;
            if(ctx->GetData(disjoint.Get(),&clock,sizeof(clock),flags)==S_OK &&
               !clock.Disjoint && clock.Frequency &&
               ctx->GetData(first.Get(),&a,sizeof(a),flags)==S_OK &&
               ctx->GetData(last.Get(),&b,sizeof(b),flags)==S_OK && b>=a)
                times.compute=std::fmax(0.,times.compute)+1000.*double(b-a)/double(clock.Frequency);
            else times.compute=-1.;
        } else times.compute=-1.;
        return Status::ready;
    }
    template<class In,class Out,class Args>
    Status run(Stage<In,Out,Args>& stage,const In* in,Out* out,unsigned n,Times& times,
               const Args& args,bool compact=false) noexcept {
        const Status status=submit(stage,in,out,n,times,args,compact);
        return status==Status::ready ? collect(stage,out,n,times) : status;
    }
public:
    wchar_t adapter[128]{};
    static constexpr unsigned entries=ir::planckSize*ir::bands;
    // Simulation buffers. Only standalone diagnostics allocate the additional
    // legacy shader, input, output, staging buffer and host mirror on demand.
    static constexpr unsigned bufferBytes=entries*sizeof(float)+sizeof(Count)+decltype(downward)::bytes+
        decltype(heat)::bytes+decltype(upward)::bytes+decltype(transport)::bytes;
    static constexpr unsigned mirrorBytes=tileCapacity*sizeof(Compact)+decltype(downward)::mirrorSize+
        decltype(heat)::mirrorSize+decltype(upward)::mirrorSize+decltype(transport)::mirrorSize;
    Status init(bool warp=false) {
        const D3D_FEATURE_LEVEL level=D3D_FEATURE_LEVEL_11_0;
        if(FAILED(D3D11CreateDevice(nullptr,warp ? D3D_DRIVER_TYPE_WARP : D3D_DRIVER_TYPE_HARDWARE,
              nullptr,0,&level,1,D3D11_SDK_VERSION,device.GetAddressOf(),nullptr,ctx.GetAddressOf())))
            return Status::unavailable;
        ComPtr<IDXGIDevice> dxgi;
        ComPtr<IDXGIAdapter> card;
        ComPtr<IDXGIAdapter1> info;
        DXGI_ADAPTER_DESC1 desc{};
        const bool identified=SUCCEEDED(device.As(&dxgi)) && SUCCEEDED(dxgi->GetAdapter(card.GetAddressOf())) &&
            SUCCEEDED(card.As(&info)) && SUCCEEDED(info->GetDesc1(&desc));
        if(identified) wcscpy_s(adapter,desc.Description);
        // Some VMs return the Basic Render Driver for HARDWARE without
        // setting DXGI_ADAPTER_FLAG_SOFTWARE. Never time it as a physical GPU.
        if(!warp && (!identified || !adapter[0] || (desc.Flags&DXGI_ADAPTER_FLAG_SOFTWARE) ||
                     (desc.VendorId==0x1414 && desc.DeviceId==0x008c) ||
                     std::wcscmp(adapter,L"Microsoft Basic Render Driver")==0))
            return Status::unavailable;
        Status status=create(downward,106,"downward.hlsl",false,true);
        if(status==Status::ready) status=create(heat,107,"thermal.hlsl");
        if(status==Status::ready) status=create(upward,105,"column.hlsl",true);
        if(status==Status::ready) status=create(transport,108,"horizontal.hlsl");
        if(status!=Status::ready) return status;
        packed.reset(new(std::nothrow) Compact[tileCapacity]);
        if(!packed || FAILED(buffer(sizeof(Count),0,D3D11_BIND_CONSTANT_BUFFER,thermalSize)) ||
           FAILED(buffer(entries*sizeof(float),sizeof(float),D3D11_BIND_SHADER_RESOURCE,planck)))
            return Status::memory;
        D3D11_SHADER_RESOURCE_VIEW_DESC s{};
        s.ViewDimension=D3D11_SRV_DIMENSION_BUFFER;
        s.Buffer.NumElements=entries;
        if(FAILED(device->CreateShaderResourceView(planck.Get(),&s,weights.GetAddressOf()))) return Status::memory;
        float table[entries];
        for(unsigned j=0;j<entries;++j) table[j]=float(ir::tables().planck[j/ir::bands][j%ir::bands]);
        ctx->UpdateSubresource(planck.Get(),0,nullptr,table,0,0);
        ctx->CSSetShaderResources(1,1,weights.GetAddressOf());
        ctx->CSSetConstantBuffers(1,1,thermalSize.GetAddressOf());
        timing=query(D3D11_QUERY_TIMESTAMP_DISJOINT,disjoint) &&
               query(D3D11_QUERY_TIMESTAMP,first) && query(D3D11_QUERY_TIMESTAMP,last);
        initialized=true;
        return Status::ready;
    }
    bool pipeline() const noexcept override { return true; }
    bool resident() const noexcept override { return true; }
    Status beginDown(const down::Input* in,down::Result* out,unsigned n,Times& times) noexcept override {
        const Status status=submit(downward,in,out,n,times,down::constants(n));
        if(status==Status::ready) {
            available=0;
            pending=out;
            submitted=n;
            ctx->Flush(); // let CPU preparation overlap the dispatch and its staging copy
        }
        return status;
    }
    Status endDown(Times& times) noexcept override {
        if(!pending) return Status::unavailable;
        const Status status=collect(downward,pending,submitted,times);
        pending=nullptr;
        if(status==Status::ready) available=submitted;
        return status;
    }
    Status thermal(const thermalgpu::Input* in,thermalgpu::Result* out,unsigned n,Times& times) noexcept override {
        if(!initialized || pending || !in || !out || !n || n>tileCapacity) return Status::unavailable;
        // D3D11 updates constant buffers as a whole. Geometry in b0 stays
        // fixed, only the small b1 changes for a different tile size.
        const auto startedAt=Clock::now();
        static const auto geometry=thermalgpu::constants(0);
        if(thermalCount.columns!=n) {
            thermalCount.columns=n;
            ctx->UpdateSubresource(thermalSize.Get(),0,nullptr,&thermalCount,0,0);
            times.bytes+=sizeof(Count);
        } else times.skipped+=sizeof(Count);
        times.upload+=elapsed(startedAt);
        return run(heat,in,out,n,times,geometry);
    }
    Status columns(const Input* in,Result* out,unsigned n,Times& times) noexcept override {
        if(!in || !out || !n || n!=available) return Status::unavailable;
        available=0;
        const auto startedAt=Clock::now();
        for(unsigned i=0;i<n;++i) {
            std::memcpy(packed[i].surface,in+i,sizeof(packed[i].surface));
            const auto* row=reinterpret_cast<const unsigned char*>(in+i);
            std::memcpy(packed[i].transport,row+offsetof(Input,offset),sizeof(packed[i].transport));
        }
        times.upload+=elapsed(startedAt);
        return run(upward,packed.get(),out,n,times,constants(n),true);
    }
    Status horizontal(const horizontal::Input* in,horizontal::Result* out,unsigned n,Times& times) noexcept override {
        return run(transport,in,out,n,times,horizontal::constants(n));
    }
    Status dispatch(const Input* in,Result* out,unsigned n,Times& times) noexcept override {
        if(!initialized || pending || !in || !out || !n || n>tileCapacity) return Status::unavailable;
        if(!full.dest) {
            const Status status=create(full,105,"column.hlsl");
            if(status!=Status::ready) {
                full={};
                return status;
            }
        }
        return run(full,in,out,n,times,constants(n));
    }
};
} // namespace mars::co2
