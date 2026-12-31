#pragma once
#include "../../sim/step/co2.hpp"
#include <d3d11.h>
#include <d3dcompiler.h>
#include <wrl/client.h>
#include <chrono>
#include <cstring>
#include <cstdio>

namespace mars::co2 {
// Optional FP64 stages. Each kernel owns its resources, not the context.
// The caller owns any persistent read-only lookup at t2.
// The optional finer UAV stride allows spectral workers to write
// independent bands directly without dynamic indexing of a local array.
template<class In,class Out,unsigned capacity,unsigned outputStride=sizeof(Out),unsigned workers=1>
class ExactKernel {
    template<class T> using Ptr=Microsoft::WRL::ComPtr<T>;
    using Clock=std::chrono::steady_clock;
    Ptr<ID3D11ComputeShader> shader;
    Ptr<ID3D11Buffer> params,input,output,staging;
    Ptr<ID3D11ShaderResourceView> source;
    Ptr<ID3D11UnorderedAccessView> dest;
    Ptr<ID3D11Query> disjoint,first,last;
    bool started=false,timing=false;
    Status status=Status::unavailable;
    static double ms(Clock::time_point t) {
        return std::chrono::duration<double,std::milli>(Clock::now()-t).count();
    }
    Status init(ID3D11Device* d,int id) {
        D3D11_FEATURE_DATA_DOUBLES support{};
        if(FAILED(d->CheckFeatureSupport(D3D11_FEATURE_DOUBLES,&support,sizeof support)) ||
           !support.DoublePrecisionFloatShaderOps) return Status::unavailable;
        auto r=FindResourceW(nullptr,MAKEINTRESOURCEW(id),MAKEINTRESOURCEW(10));
        if(!r) return Status::shader;
        const void* src=LockResource(LoadResource(nullptr,r));
        Ptr<ID3DBlob> code,errors;
        if(!src || FAILED(D3DCompile(src,SizeofResource(nullptr,r),nullptr,nullptr,nullptr,"main","cs_5_0",
             D3DCOMPILE_ENABLE_STRICTNESS|D3DCOMPILE_IEEE_STRICTNESS|D3DCOMPILE_OPTIMIZATION_LEVEL3,
             0,code.GetAddressOf(),errors.GetAddressOf()))) {
            if(errors) std::fwrite(errors->GetBufferPointer(),1,errors->GetBufferSize(),stderr);
            return Status::shader;
        }
        if(FAILED(d->CreateComputeShader(code->GetBufferPointer(),code->GetBufferSize(),
                                          nullptr,shader.GetAddressOf()))) return Status::shader;
        auto make=[&](UINT size,UINT stride,UINT flags,Ptr<ID3D11Buffer>& b) {
            D3D11_BUFFER_DESC desc{};
            desc.ByteWidth=size;
            desc.Usage=flags ? D3D11_USAGE_DEFAULT : D3D11_USAGE_STAGING;
            desc.BindFlags=flags;
            if(!flags) desc.CPUAccessFlags=D3D11_CPU_ACCESS_READ;
            if(stride) desc.MiscFlags=D3D11_RESOURCE_MISC_BUFFER_STRUCTURED;
            desc.StructureByteStride=stride;
            return SUCCEEDED(d->CreateBuffer(&desc,nullptr,b.GetAddressOf()));
        };
        if(!make(16,0,D3D11_BIND_CONSTANT_BUFFER,params) ||
           !make(sizeof(In)*capacity,sizeof(In),D3D11_BIND_SHADER_RESOURCE,input) ||
           !make(sizeof(Out)*capacity,outputStride,D3D11_BIND_UNORDERED_ACCESS,output) ||
           !make(sizeof(Out)*capacity,0,0,staging)) return Status::memory;
        D3D11_SHADER_RESOURCE_VIEW_DESC s{};
        s.ViewDimension=D3D11_SRV_DIMENSION_BUFFER;
        s.Buffer.NumElements=capacity;
        D3D11_UNORDERED_ACCESS_VIEW_DESC u{};
        u.ViewDimension=D3D11_UAV_DIMENSION_BUFFER;
        u.Buffer.NumElements=capacity*(sizeof(Out)/outputStride);
        if(FAILED(d->CreateShaderResourceView(input.Get(),&s,source.GetAddressOf())) ||
           FAILED(d->CreateUnorderedAccessView(output.Get(),&u,dest.GetAddressOf()))) return Status::memory;
        auto query=[&](D3D11_QUERY type,Ptr<ID3D11Query>& q) {
            D3D11_QUERY_DESC info{type,0};
            return SUCCEEDED(d->CreateQuery(&info,q.GetAddressOf()));
        };
        timing=query(D3D11_QUERY_TIMESTAMP_DISJOINT,disjoint) && query(D3D11_QUERY_TIMESTAMP,first)
            && query(D3D11_QUERY_TIMESTAMP,last);
        return Status::ready;
    }
public:
    static_assert(sizeof(In)<=2048 && sizeof(Out)<=2048 && sizeof(In)%4==0 && sizeof(Out)%4==0);
    static_assert(outputStride>0 && outputStride%4==0 && sizeof(Out)%outputStride==0);
    static_assert(workers>0 && (capacity*workers+63)/64<=65535);
    static constexpr unsigned bytes=16+capacity*(sizeof(In)+2*sizeof(Out));
    Status run(ID3D11Device* d,ID3D11DeviceContext* ctx,int id,const In* in,Out* out,
               unsigned n,Times& times) noexcept {
        times={};
        if(!d || !ctx || !n || n>capacity) return Status::unavailable;
        if(!started) { status=init(d,id); started=true; }
        if(status!=Status::ready) return status;
        const UINT args[]={n,0,0,0};
        auto start=Clock::now();
        ctx->CSSetShader(shader.Get(),nullptr,0);
        ctx->CSSetConstantBuffers(0,1,params.GetAddressOf());
        ctx->CSSetShaderResources(0,1,source.GetAddressOf());
        ctx->CSSetUnorderedAccessViews(0,1,dest.GetAddressOf(),nullptr);
        D3D11_BOX region{0,0,0,n*UINT(sizeof(In)),1,1};
        ctx->UpdateSubresource(params.Get(),0,nullptr,args,0,0);
        ctx->UpdateSubresource(input.Get(),0,&region,in,0,0);
        times.upload=ms(start);
        start=Clock::now();
        if(timing) { ctx->Begin(disjoint.Get()); ctx->End(first.Get()); }
        ctx->Dispatch((n*workers+63)/64,1,1);
        if(timing) { ctx->End(last.Get()); ctx->End(disjoint.Get()); }
        region.right=n*UINT(sizeof(Out));
        ctx->CopySubresourceRegion(staging.Get(),0,0,0,0,output.Get(),0,&region);
        D3D11_MAPPED_SUBRESOURCE mapped{};
        const HRESULT hr=ctx->Map(staging.Get(),0,D3D11_MAP_READ,0,&mapped);
        if(FAILED(hr)) return status=hr==E_OUTOFMEMORY ? Status::memory : Status::device;
        times.wait=ms(start);
        start=Clock::now();
        std::memcpy(out,mapped.pData,n*sizeof(Out));
        ctx->Unmap(staging.Get(),0);
        times.read=ms(start);
        if(FAILED(d->GetDeviceRemovedReason())) return status=Status::device;
        if(timing) {
            D3D11_QUERY_DATA_TIMESTAMP_DISJOINT clock{};
            UINT64 a=0,b=0;
            const UINT flags=D3D11_ASYNC_GETDATA_DONOTFLUSH;
            if(ctx->GetData(disjoint.Get(),&clock,sizeof(clock),flags)==S_OK &&
               !clock.Disjoint && clock.Frequency &&
               ctx->GetData(first.Get(),&a,sizeof(a),flags)==S_OK &&
               ctx->GetData(last.Get(),&b,sizeof(b),flags)==S_OK && b>=a)
                times.compute=1000.*double(b-a)/double(clock.Frequency);
        }
        return Status::ready;
    }
};
} // namespace mars::co2
