#pragma once
#ifdef _WIN32
#ifndef NOMINMAX
#define NOMINMAX
#endif
#include <windows.h>
#endif
#include "../../sim/planet/grid.hpp"
#include "../../sim/step/co2.hpp"
#include "exact.hpp"
#include <memory>
#include <new>
#include <d3d11.h>
#include <string>
#include <d3dcompiler.h>
#include <wrl/client.h>
#include <chrono>
#include <cstring>

namespace mars::co2 {
using Microsoft::WRL::ComPtr;

// A separate compute context. Never touch the renderer or the swap chain.
class DirectCompute final : public Backend {
    using Clock=std::chrono::steady_clock;
    static double elapsed(Clock::time_point startedAt) {
        return std::chrono::duration<double,std::milli>(Clock::now()-startedAt).count();
    }
    ComPtr<ID3D11Device> device;
    ComPtr<ID3D11DeviceContext> ctx;
    ComPtr<ID3D11ComputeShader> shader;
    ComPtr<ID3D11Buffer> arguments,input,output,staging,spectrum;
    ComPtr<ID3D11ShaderResourceView> source,weights;
    ComPtr<ID3D11UnorderedAccessView> dest;
    ComPtr<ID3D11Query> disjoint,first,last;
    bool timing=false;
    using OpticalKernel=ExactKernel<ir::OpticalInput,ir::Slabs,cellCount,sizeof(double),ir::bands>;
    OpticalKernel opticalKernel;
    ComPtr<ID3D11ShaderResourceView> opticalLookup;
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
    using WindKernel=ExactKernel<wind::Input,wind::Result,cellCount+1>;
    WindKernel windKernel;
    static constexpr unsigned windBufferBytes=WindKernel::bytes;
    bool supportsDouble() const noexcept {
        D3D11_FEATURE_DATA_DOUBLES caps{};
        return device && SUCCEEDED(device->CheckFeatureSupport(D3D11_FEATURE_DOUBLES,&caps,sizeof caps))
               && caps.DoublePrecisionFloatShaderOps;
    }
    bool supportsWind() const noexcept override { return supportsDouble(); }
    Status windFields(const wind::Input* in,wind::Result* out,unsigned n,Times& times) noexcept override {
        return windKernel.run(device.Get(),ctx.Get(),106,in,out,n,times);
    }
    wchar_t adapter[128]{};
    static constexpr unsigned opticalTableBytes=ir::tableRows*sizeof(ir::Spectrum);
    static constexpr unsigned opticalBufferBytes=OpticalKernel::bytes+opticalTableBytes;
    bool supportsOptics() const noexcept override { return supportsDouble(); }
    Status optics(const ir::OpticalInput* in,ir::Slabs* out,unsigned n,Times& times) noexcept override {
        if(!ctx || !device) return Status::unavailable;
        if(!opticalLookup) {
            if(!supportsOptics()) return Status::unavailable;
            std::unique_ptr<ir::Spectrum[]> table(new(std::nothrow) ir::Spectrum[ir::tableRows]);
            if(!table) return Status::memory;
            ir::opticalTable(table.get());
            D3D11_BUFFER_DESC b{};
            b.ByteWidth=opticalTableBytes;
            b.Usage=D3D11_USAGE_IMMUTABLE;
            b.BindFlags=D3D11_BIND_SHADER_RESOURCE;
            b.MiscFlags=D3D11_RESOURCE_MISC_BUFFER_STRUCTURED;
            b.StructureByteStride=sizeof(double);
            D3D11_SUBRESOURCE_DATA data{table.get(),0,0};
            ComPtr<ID3D11Buffer> lookup;
            D3D11_SHADER_RESOURCE_VIEW_DESC s{};
            s.ViewDimension=D3D11_SRV_DIMENSION_BUFFER;
            s.Buffer.NumElements=ir::tableRows*ir::bands;
            if(FAILED(device->CreateBuffer(&b,&data,lookup.GetAddressOf())) ||
               FAILED(device->CreateShaderResourceView(lookup.Get(),&s,opticalLookup.GetAddressOf())))
                return Status::memory;
        }
        ctx->CSSetShaderResources(2,1,opticalLookup.GetAddressOf());
        return opticalKernel.run(device.Get(),ctx.Get(),107,in,out,n,times);
    }
    static constexpr unsigned entries=spectralEntries;
    static constexpr unsigned bufferBytes=sizeof(Constants)+entries*sizeof(float)+cellCount*(sizeof(Input)+2*sizeof(Result));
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
        auto res=FindResourceW(nullptr,MAKEINTRESOURCEW(105),MAKEINTRESOURCEW(10));
        if(!res) return Status::shader;
        const void* script=LockResource(LoadResource(nullptr,res));
        if(!script || FAILED(D3DCompile(script,SizeofResource(nullptr,res),"column.hlsl",nullptr,nullptr,"main","cs_5_0",
                             D3DCOMPILE_ENABLE_STRICTNESS|D3DCOMPILE_OPTIMIZATION_LEVEL3,0,
                             code.GetAddressOf(),errors.GetAddressOf()))) {
            if(errors) std::fwrite(errors->GetBufferPointer(),1,errors->GetBufferSize(),stderr);
            return Status::shader;
        }
        if(FAILED(device->CreateComputeShader(code->GetBufferPointer(),code->GetBufferSize(),
                                            nullptr,shader.GetAddressOf()))) return Status::shader;
        if(FAILED(buffer(sizeof(Constants),0,D3D11_BIND_CONSTANT_BUFFER,arguments)) ||
           FAILED(buffer(cellCount*sizeof(Input),sizeof(Input),D3D11_BIND_SHADER_RESOURCE,input)) ||
           FAILED(buffer(cellCount*sizeof(Result),sizeof(Result),D3D11_BIND_UNORDERED_ACCESS,output)) ||
           FAILED(buffer(entries*sizeof(float),sizeof(float),D3D11_BIND_SHADER_RESOURCE,spectrum)) ||
           FAILED(buffer(cellCount*sizeof(Result),0,0,staging))) return Status::memory;
        D3D11_SHADER_RESOURCE_VIEW_DESC s{};
        s.ViewDimension=D3D11_SRV_DIMENSION_BUFFER;
        s.Buffer.NumElements=cellCount;
        D3D11_UNORDERED_ACCESS_VIEW_DESC u{};
        u.ViewDimension=D3D11_UAV_DIMENSION_BUFFER;
        u.Buffer.NumElements=cellCount;
        if(FAILED(device->CreateShaderResourceView(input.Get(),&s,source.GetAddressOf())) ||
           FAILED(device->CreateUnorderedAccessView(output.Get(),&u,dest.GetAddressOf()))) return Status::memory;
        s.Buffer.NumElements=entries;
        if(FAILED(device->CreateShaderResourceView(spectrum.Get(),&s,weights.GetAddressOf()))) return Status::memory;
        float table[entries];
        for(unsigned j=0;j<entries;++j) table[j]=spectralValue(j);
        ctx->UpdateSubresource(spectrum.Get(),0,nullptr,table,0,0);
        timing=query(D3D11_QUERY_TIMESTAMP_DISJOINT,disjoint) &&
               query(D3D11_QUERY_TIMESTAMP,first) && query(D3D11_QUERY_TIMESTAMP,last);
        return Status::ready;
    }
    Status dispatch(const Input* in,Result* out,unsigned n,Times& times) noexcept override {
        if(!ctx || !dest || !n || n>cellCount) return Status::unavailable;
        const auto data=constants(n);
        D3D11_BOX region{0,0,0,n*UINT(sizeof(Input)),1,1};
        auto startedAt=Clock::now();
        ctx->CSSetShaderResources(1,1,weights.GetAddressOf());
        ctx->CSSetShader(shader.Get(),nullptr,0);
        ctx->CSSetConstantBuffers(0,1,arguments.GetAddressOf());
        ctx->CSSetShaderResources(0,1,source.GetAddressOf());
        ctx->CSSetUnorderedAccessViews(0,1,dest.GetAddressOf(),nullptr);
        ctx->UpdateSubresource(arguments.Get(),0,nullptr,&data,0,0);
        ctx->UpdateSubresource(input.Get(),0,&region,in,0,0);
        times.upload=elapsed(startedAt);
        startedAt=Clock::now();
        if(timing) { ctx->Begin(disjoint.Get()); ctx->End(first.Get()); }
        ctx->Dispatch((n+63)/64,1,1);
        if(timing) { ctx->End(last.Get()); ctx->End(disjoint.Get()); }
        region.right=n*UINT(sizeof(Result));
        ctx->CopySubresourceRegion(staging.Get(),0,0,0,0,output.Get(),0,&region);
        D3D11_MAPPED_SUBRESOURCE read{};
        const HRESULT hr=ctx->Map(staging.Get(),0,D3D11_MAP_READ,0,&read);
        if(FAILED(hr)) return hr==E_OUTOFMEMORY ? Status::memory : Status::device;
        times.wait=elapsed(startedAt);
        startedAt=Clock::now();
        std::memcpy(out,read.pData,n*sizeof(Result));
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
