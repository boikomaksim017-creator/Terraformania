#pragma once
#include "grid.hpp"
#include "co2.hpp"
#include <d3d11.h>
#include <d3dcompiler.h>
#include <wrl/client.h>
#include <chrono>
#include <cstring>

namespace mars::co2 {
using Microsoft::WRL::ComPtr;

// A separate compute context. Never touch the renderer or the swap chain.
// All physical constants come from the same C++ definitions as Equation.
inline constexpr char shaderSource[]=R"hlsl(
cbuffer Physics : register(b0) {
    float molar,gravity,latent,gasConstant;
    float referenceK,referencePa,sigma;
    uint steps;
    uint count;
};
struct Condition {
    float gas,mass,moles,endpoint;
    float dt,slope,radiating,forcing;
};
StructuredBuffer<Condition> inputs : register(t0);
RWStructuredBuffer<uint> intervals : register(u0);

[numthreads(64,1,1)]
void main(uint3 id : SV_DispatchThreadID) {
    if(id.x>=count) return;
    Condition c=inputs[id.x];
    float lo=min(0.0,c.endpoint),hi=max(0.0,c.endpoint);
    uint index=0;
    [loop] for(uint j=0;j<steps;++j) {
        float m=(lo+hi)*0.5;
        float n=(c.gas-m)/molar;
        float total=c.moles-m/molar;
        float p=total>0.0 ? gravity*(c.mass-m)*n/total : 0.0;
        float t=0.0;
        if(p>0.0) t=1.0/(1.0/referenceK-gasConstant/(latent*molar)*log(p/referencePa));
        float energy=c.dt*(c.slope*t+c.radiating*(sigma*t*t*t*t)-c.forcing);
        index<<=1;
        if(energy>m*latent) { lo=m; index|=1u; }
        else hi=m;
    }
    intervals[id.x]=index;
}
)hlsl";

class DirectCompute final : public Backend {
    using Clock=std::chrono::steady_clock;
    static double elapsed(Clock::time_point startedAt) {
        return std::chrono::duration<double,std::milli>(Clock::now()-startedAt).count();
    }
    struct Constants {
        float molar,gravity,latent,gasConstant,referenceK,referencePa,sigma;
        uint32_t steps,count,padding[3];
    };
    static_assert(sizeof(Constants)==48);
    ComPtr<ID3D11Device> device;
    ComPtr<ID3D11DeviceContext> ctx;
    ComPtr<ID3D11ComputeShader> shader;
    ComPtr<ID3D11Buffer> arguments,input,output,staging;
    ComPtr<ID3D11ShaderResourceView> source;
    ComPtr<ID3D11UnorderedAccessView> dest;
    ComPtr<ID3D11Query> disjoint,first,last;
    bool timing=false;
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
public:
    wchar_t adapter[128]{};
    static constexpr unsigned bufferBytes=sizeof(Constants)+cellCount*(sizeof(Input)+2*sizeof(uint32_t));
    Status init(bool warp=false) {
        const D3D_FEATURE_LEVEL level=D3D_FEATURE_LEVEL_11_0;
        if(FAILED(D3D11CreateDevice(nullptr,warp ? D3D_DRIVER_TYPE_WARP : D3D_DRIVER_TYPE_HARDWARE,
              nullptr,0,&level,1,D3D11_SDK_VERSION,device.GetAddressOf(),nullptr,ctx.GetAddressOf())))
            return Status::unavailable;
        ComPtr<IDXGIDevice> dxgi;
        ComPtr<IDXGIAdapter> card;
        DXGI_ADAPTER_DESC desc{};
        if(SUCCEEDED(device.As(&dxgi)) && SUCCEEDED(dxgi->GetAdapter(card.GetAddressOf())) &&
           SUCCEEDED(card->GetDesc(&desc))) wcscpy_s(adapter,desc.Description);
        ComPtr<ID3DBlob> code,errors;
        if(FAILED(D3DCompile(shaderSource,sizeof(shaderSource)-1,"co2",nullptr,nullptr,"main","cs_5_0",
                             D3DCOMPILE_ENABLE_STRICTNESS|D3DCOMPILE_OPTIMIZATION_LEVEL3,0,
                             code.GetAddressOf(),errors.GetAddressOf()))) {
            if(errors) std::fwrite(errors->GetBufferPointer(),1,errors->GetBufferSize(),stderr);
            return Status::shader;
        }
        if(FAILED(device->CreateComputeShader(code->GetBufferPointer(),code->GetBufferSize(),
                                            nullptr,shader.GetAddressOf()))) return Status::shader;
        if(FAILED(buffer(sizeof(Constants),0,D3D11_BIND_CONSTANT_BUFFER,arguments)) ||
           FAILED(buffer(cellCount*sizeof(Input),sizeof(Input),D3D11_BIND_SHADER_RESOURCE,input)) ||
           FAILED(buffer(cellCount*4,4,D3D11_BIND_UNORDERED_ACCESS,output)) ||
           FAILED(buffer(cellCount*4,0,0,staging))) return Status::memory;
        D3D11_SHADER_RESOURCE_VIEW_DESC s{};
        s.ViewDimension=D3D11_SRV_DIMENSION_BUFFER;
        s.Buffer.NumElements=cellCount;
        D3D11_UNORDERED_ACCESS_VIEW_DESC u{};
        u.ViewDimension=D3D11_UAV_DIMENSION_BUFFER;
        u.Buffer.NumElements=cellCount;
        if(FAILED(device->CreateShaderResourceView(input.Get(),&s,source.GetAddressOf())) ||
           FAILED(device->CreateUnorderedAccessView(output.Get(),&u,dest.GetAddressOf()))) return Status::memory;
        ctx->CSSetShader(shader.Get(),nullptr,0);
        ctx->CSSetConstantBuffers(0,1,arguments.GetAddressOf());
        ctx->CSSetShaderResources(0,1,source.GetAddressOf());
        ctx->CSSetUnorderedAccessViews(0,1,dest.GetAddressOf(),nullptr);
        timing=query(D3D11_QUERY_TIMESTAMP_DISJOINT,disjoint) &&
               query(D3D11_QUERY_TIMESTAMP,first) && query(D3D11_QUERY_TIMESTAMP,last);
        return Status::ready;
    }
    Status dispatch(const Input* in,uint32_t* out,unsigned n,Times& times) noexcept override {
        if(!ctx || !dest || !n || n>cellCount) return Status::unavailable;
        const Constants data{float(gases[CO2].molar),float(gravity),float(latentCO2),float(gasConstant),
                             float(dryReferenceK),float(dryReferencePa),float(ir::sigma),prefix,n,{}};
        D3D11_BOX region{0,0,0,n*UINT(sizeof(Input)),1,1};
        auto startedAt=Clock::now();
        ctx->UpdateSubresource(arguments.Get(),0,nullptr,&data,0,0);
        ctx->UpdateSubresource(input.Get(),0,&region,in,0,0);
        times.upload=elapsed(startedAt);
        startedAt=Clock::now();
        if(timing) { ctx->Begin(disjoint.Get()); ctx->End(first.Get()); }
        ctx->Dispatch((n+63)/64,1,1);
        if(timing) { ctx->End(last.Get()); ctx->End(disjoint.Get()); }
        region.right=n*4;
        ctx->CopySubresourceRegion(staging.Get(),0,0,0,0,output.Get(),0,&region);
        D3D11_MAPPED_SUBRESOURCE read{};
        const HRESULT hr=ctx->Map(staging.Get(),0,D3D11_MAP_READ,0,&read);
        if(FAILED(hr)) return hr==E_OUTOFMEMORY ? Status::memory : Status::device;
        times.wait=elapsed(startedAt);
        startedAt=Clock::now();
        std::memcpy(out,read.pData,n*sizeof(uint32_t));
        ctx->Unmap(staging.Get(),0);
        times.read=elapsed(startedAt);
        if(FAILED(device->GetDeviceRemovedReason())) return Status::device;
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
