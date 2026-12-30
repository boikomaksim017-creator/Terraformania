#pragma once
#include <d3d11.h>
#include <d3dcompiler.h>
#include <wrl/client.h>
#include <cstdio>
#include "globe.hpp"
#include "ground.hpp"
#include "../view/scale.hpp"
#include "shaders.hpp"
#include "../view/instruments.hpp"

namespace mars {
using Microsoft::WRL::ComPtr;

class DirectRenderer {
    ComPtr<ID3D11Device> device;
    ComPtr<ID3D11DeviceContext> ctx;
    ComPtr<IDXGISwapChain> swap;
    ComPtr<ID3D11Texture2D> target;
    ComPtr<ID3D11RenderTargetView> view;
    ComPtr<ID3D11DepthStencilView> moonDepth;
    ComPtr<ID3D11VertexShader> vs;
    ComPtr<ID3D11PixelShader> ps;
    ComPtr<ID3D11BlendState> blendState;
    ComPtr<ID3D11Buffer> constants;

    ComPtr<ID3D11ShaderResourceView> map,weatherMap,sheetMap;
    ComPtr<ID3D11Texture2D> weather,sheetTexture;
    unsigned uploaded=~0u;
    ComPtr<ID3D11SamplerState> sampler;
    unsigned surveyVersion=0;
    std::vector<Light> lights;
    struct Data {
        float w,h,scale,span,cy,orbital,reference,base;
        UINT layer;
        float reach,padding[2];
        float front[4],right[4],up[4],solar[4],moonsData[2][4];
    } data{};
    static_assert(sizeof(Data)==144);
    struct Pair { float top,bottom; };
    struct Instance { float values[16]; };
    struct Mark { float values[8]; };
    std::vector<Pair> edges;
    std::vector<Instance> stones;
    std::vector<Stone> casters;
    std::vector<Mark> marks;
    Surface mesh;
    Camera previous{};
    double oldThreshold=0;
    int gridDpi=0;
    double gridSpan=0;
    ScaleMode gridMode=ScaleMode::hidden;

    // Structured buffers grow only when necessary. Geometry survives exposure,
    // grid changes and diagnostic refreshes without any per-pixel CPU upload.
    struct Stream {
        ComPtr<ID3D11Buffer> buffer;
        ComPtr<ID3D11ShaderResourceView> resource;
        UINT capacity=0;
        template<class T>
        bool upload(DirectRenderer& renderer,const std::vector<T>& items) {
            if(items.empty()) return true;
            if(items.size()>capacity) {
                capacity=UINT(items.size())+128;
                D3D11_BUFFER_DESC b{};
                b.ByteWidth=capacity*UINT(sizeof(T));
                b.BindFlags=D3D11_BIND_SHADER_RESOURCE;
                b.MiscFlags=D3D11_RESOURCE_MISC_BUFFER_STRUCTURED;
                b.StructureByteStride=UINT(sizeof(T));
                D3D11_SHADER_RESOURCE_VIEW_DESC desc{};
                desc.ViewDimension=D3D11_SRV_DIMENSION_BUFFER;
                desc.Buffer.NumElements=capacity;
                if(FAILED(renderer.device->CreateBuffer(&b,nullptr,buffer.ReleaseAndGetAddressOf())) ||
                   FAILED(renderer.device->CreateShaderResourceView(buffer.Get(),&desc,resource.ReleaseAndGetAddressOf())))
                    return false;
            }
            D3D11_BOX range{0,0,0,UINT(items.size()*sizeof(T)),1,1};
            renderer.ctx->UpdateSubresource(buffer.Get(),0,&range,items.data(),0,0);
            return true;
        }
    } edgeBuffer,stoneBuffer,markBuffer,lightBuffer,bodyBuffer[2],orbitBuffer;
    std::vector<Mark> orbitInk;

    bool resize(int width,int height) {
        if(width==mesh.w && height==mesh.h && view) return true;
        if(!mesh.resize(width,height,false)) return false;
        oldThreshold=0;
        gridDpi=0;
        ctx->OMSetRenderTargets(0,nullptr,nullptr);
        moonDepth.Reset();
        view.Reset();
        target.Reset();
        if(swap) {
            if(FAILED(swap->ResizeBuffers(0,UINT(width),UINT(height),DXGI_FORMAT_UNKNOWN,0)) ||
               FAILED(swap->GetBuffer(0,IID_PPV_ARGS(target.GetAddressOf())))) return false;
        } else {
            // Off-screen target for CI. Exactly the same shaders and draw calls.
            D3D11_TEXTURE2D_DESC t{};
            t.Width=UINT(width); t.Height=UINT(height);
            t.MipLevels=t.ArraySize=t.SampleDesc.Count=1;
            t.Format=DXGI_FORMAT_B8G8R8A8_UNORM;
            t.BindFlags=D3D11_BIND_RENDER_TARGET;
            if(FAILED(device->CreateTexture2D(&t,nullptr,&target))) return false;
        }
        return SUCCEEDED(device->CreateRenderTargetView(target.Get(),nullptr,&view));
    }

    bool compile(const char* function,const char* profile,ID3DBlob** code) {
        ComPtr<ID3DBlob> error;
        HRESULT hr=D3DCompile(shaders,sizeof(shaders)-1,"Mars",nullptr,nullptr,function,profile,
                              D3DCOMPILE_OPTIMIZATION_LEVEL3,0,code,&error);
        if(error) {
            const char* message=static_cast<const char*>(error->GetBufferPointer());
            OutputDebugStringA(message);
            std::fprintf(stderr,"%s\n",message);
        }
        return SUCCEEDED(hr);
    }
    void draw(UINT pass,UINT instances) {
        if(!instances) return;
        data.layer=pass;
        ctx->UpdateSubresource(constants.Get(),0,nullptr,&data,0,0);
        ctx->DrawInstanced(4,instances,0,0);
    }
    Stream overlayBuffer,colourBuffer;
    unsigned colourRevision=0;
    std::vector<Mark> overlayInk;
    bool overlay(const std::vector<probe::Rect>& items,unsigned revision=0) {
        if(items.empty()) return true;
        auto& stream=revision ? colourBuffer : overlayBuffer;
        if(!revision || colourRevision!=revision) {
            overlayInk.clear();
            for(const auto& r:items) {
                const Pixel col=r.colour;
                overlayInk.push_back({{float(r.x),float(r.y),float(r.x+r.w),float(r.y+r.h),
                    float(col>>16)/255.f,float((col>>8)&255)/255.f,float(col&255)/255.f,float(r.alpha)/256.f}});
            }
            if(!stream.upload(*this,overlayInk)) return false;
            if(revision) colourRevision=revision;
        }
        ctx->VSSetShaderResources(2,1,stream.resource.GetAddressOf());
        ctx->PSSetShaderResources(2,1,stream.resource.GetAddressOf());
        ctx->OMSetBlendState(blendState.Get(),nullptr,0xffffffff);
        draw(2,UINT(items.size()));
        return true;
    }
    bool globeResources() {
        if(map && sampler) return true;
        if(atlas().material.empty()) return false;
        D3D11_TEXTURE2D_DESC t{};
        t.Width=Atlas::w; t.Height=Atlas::h;
        t.MipLevels=t.ArraySize=t.SampleDesc.Count=1;
        t.Format=DXGI_FORMAT_R32G32B32A32_FLOAT;
        t.Usage=D3D11_USAGE_IMMUTABLE;
        t.BindFlags=D3D11_BIND_SHADER_RESOURCE;
        D3D11_SUBRESOURCE_DATA initMap{atlas().material.data(),UINT(Atlas::w*sizeof(Material)),0};
        ComPtr<ID3D11Texture2D> texture;
        if(FAILED(device->CreateTexture2D(&t,&initMap,&texture)) ||
           FAILED(device->CreateShaderResourceView(texture.Get(),nullptr,&map))) return false;
        t.Width=gridW; t.Height=gridH;
        t.Usage=D3D11_USAGE_DEFAULT;
        if(FAILED(device->CreateTexture2D(&t,nullptr,&weather)) ||
           FAILED(device->CreateShaderResourceView(weather.Get(),nullptr,&weatherMap))) return false;
        t.Width=iceW; t.Height=iceH*2;
        t.Format=DXGI_FORMAT_R32_FLOAT;
        if(FAILED(device->CreateTexture2D(&t,nullptr,&sheetTexture)) ||
           FAILED(device->CreateShaderResourceView(sheetTexture.Get(),nullptr,&sheetMap))) return false;
        D3D11_SAMPLER_DESC d{};
        d.Filter=D3D11_FILTER_MIN_MAG_LINEAR_MIP_POINT;
        d.AddressU=D3D11_TEXTURE_ADDRESS_WRAP;
        d.AddressV=d.AddressW=D3D11_TEXTURE_ADDRESS_CLAMP;
        d.MaxAnisotropy=1;
        d.ComparisonFunc=D3D11_COMPARISON_NEVER;
        return SUCCEEDED(device->CreateSamplerState(&d,&sampler));
    }
    void bind(int w,int h) {
        D3D11_VIEWPORT viewport{0,0,float(w),float(h),0,1};
        ctx->RSSetViewports(1,&viewport);
        ctx->OMSetRenderTargets(1,view.GetAddressOf(),nullptr);
        ctx->IASetPrimitiveTopology(D3D11_PRIMITIVE_TOPOLOGY_TRIANGLESTRIP);
        ctx->VSSetShader(vs.Get(),nullptr,0);
        ctx->PSSetShader(ps.Get(),nullptr,0);
        ctx->VSSetConstantBuffers(0,1,constants.GetAddressOf());
        ctx->PSSetConstantBuffers(0,1,constants.GetAddressOf());
    }
public:
    StoneCache cache;
    unsigned builds=0;

    bool init(HWND window,D3D_DRIVER_TYPE driver) {
        DXGI_SWAP_CHAIN_DESC desc{};
        desc.BufferDesc.Format=DXGI_FORMAT_B8G8R8A8_UNORM;
        desc.SampleDesc.Count=1;
        desc.BufferUsage=DXGI_USAGE_RENDER_TARGET_OUTPUT;
        desc.BufferCount=2;
        desc.OutputWindow=window;
        desc.Windowed=TRUE;
        desc.SwapEffect=DXGI_SWAP_EFFECT_FLIP_DISCARD;
        const D3D_FEATURE_LEVEL level=D3D_FEATURE_LEVEL_11_0;
        if(FAILED(D3D11CreateDeviceAndSwapChain(nullptr,driver,nullptr,0,&level,1,D3D11_SDK_VERSION,
                  window?&desc:nullptr,window?swap.GetAddressOf():nullptr,&device,nullptr,&ctx))) return false;
        ComPtr<ID3DBlob> vert,pixel;
        if(!compile("vsMain","vs_5_0",&vert) || !compile("psMain","ps_5_0",&pixel)) return false;
        if(FAILED(device->CreateVertexShader(vert->GetBufferPointer(),vert->GetBufferSize(),nullptr,&vs)) ||
           FAILED(device->CreatePixelShader(pixel->GetBufferPointer(),pixel->GetBufferSize(),nullptr,&ps)))
            return false;
        D3D11_BUFFER_DESC b{};
        b.ByteWidth=UINT(sizeof(Data));
        b.BindFlags=D3D11_BIND_CONSTANT_BUFFER;
        if(FAILED(device->CreateBuffer(&b,nullptr,&constants))) return false;
        D3D11_BLEND_DESC blend{};
        auto& rt=blend.RenderTarget[0];
        rt.BlendEnable=TRUE;
        rt.SrcBlend=D3D11_BLEND_SRC_ALPHA;
        rt.DestBlend=D3D11_BLEND_INV_SRC_ALPHA;
        rt.BlendOp=rt.BlendOpAlpha=D3D11_BLEND_OP_ADD;
        rt.SrcBlendAlpha=D3D11_BLEND_ONE;
        rt.DestBlendAlpha=D3D11_BLEND_ZERO;
        rt.RenderTargetWriteMask=D3D11_COLOR_WRITE_ENABLE_ALL;
        return SUCCEEDED(device->CreateBlendState(&blend,&blendState));
    }

    bool globe(int w,int h,const Orbit& orbit,double seconds,ScaleMode mode=ScaleMode::ruler,
               const probe::Overlay* ink=nullptr) {
        if(!ctx || !resize(w,h) || !globeResources()) return false;
        const GlobeView g(orbit,seconds,w,h);
        const Sun sun(seconds);
        data.w=float(w); data.h=float(h);
        auto set=[](float* out,Vec v,double val){
            out[0]=float(v.x); out[1]=float(v.y); out[2]=float(v.z); out[3]=float(val);
        };
        set(data.front,g.front,g.r);
        set(data.right,g.right,fields.chart==Chart::natural ? 0. : fields.chart==Chart::balance ? 2. : 1.);
        set(data.up,g.up,fields.chart==Chart::water ? 1. : 0.);
        set(data.solar,sun.dir,sun.flux/590.);
        const Sky sky(sun);
        for(int i=0;i<2;++i) set(data.moonsData[i],sky.centre[i]*(1./radius),moons[i].meanRadius/radius);
        data.padding[0]=float(sky.slope);
        bind(w,h);
        ctx->OMSetBlendState(nullptr,nullptr,0xffffffff);
        if(orbit.target) {
            const int id=orbit.target-1;
            const MoonView camera(orbit,sun,w,h);
            const auto& terrain=meshFor(id);
            auto& body=bodyBuffer[id];
            if(!body.resource && !body.upload(*this,terrain.vertices)) return false;
            if(!moonDepth) {
                D3D11_TEXTURE2D_DESC desc{};
                desc.Width=UINT(w); desc.Height=UINT(h);
                desc.MipLevels=desc.ArraySize=desc.SampleDesc.Count=1;
                desc.Format=DXGI_FORMAT_D32_FLOAT;
                desc.BindFlags=D3D11_BIND_DEPTH_STENCIL;
                ComPtr<ID3D11Texture2D> texture;
                if(FAILED(device->CreateTexture2D(&desc,nullptr,&texture)) ||
                   FAILED(device->CreateDepthStencilView(texture.Get(),nullptr,&moonDepth))) return false;
            }
            set(data.front,camera.front,camera.scale);
            set(data.right,camera.right,MoonMesh::cols);
            set(data.up,camera.up,0.);
            set(data.solar,camera.light,camera.gain);
            const float black[]={3.f/255.f,5.f/255.f,7.f/255.f,1.f};
            ctx->ClearRenderTargetView(view.Get(),black);
            ctx->ClearDepthStencilView(moonDepth.Get(),D3D11_CLEAR_DEPTH,1.f,0);
            ctx->OMSetRenderTargets(1,view.GetAddressOf(),moonDepth.Get());
            ctx->VSSetShaderResources(7,1,body.resource.GetAddressOf());
            draw(4,MoonMesh::rows*MoonMesh::cols);
            ctx->OMSetRenderTargets(1,view.GetAddressOf(),nullptr);
        } else {
            if(uploaded!=fields.revision) {
                ctx->UpdateSubresource(weather.Get(),0,nullptr,fields.pixels.data(),UINT(gridW*sizeof(Reading)),0);
                ctx->UpdateSubresource(sheetTexture.Get(),0,nullptr,fields.glacier.data(),UINT(iceW*sizeof(float)),0);
                uploaded=fields.revision;
            }
            ctx->PSSetShaderResources(4,1,map.GetAddressOf());
            ctx->PSSetShaderResources(5,1,weatherMap.GetAddressOf());
            ctx->PSSetShaderResources(6,1,sheetMap.GetAddressOf());
            ctx->PSSetSamplers(0,1,sampler.GetAddressOf());
            draw(3,1);
        }
        orbitInk.clear();
        orbitMarks(mesh,orbit,sun,mode,[&](int x,int y,int width,int height,Pixel col,unsigned a){
            orbitInk.push_back({{float(x),float(y),float(x+width),float(y+height),
                float(col>>16)/255.f,float((col>>8)&255)/255.f,float(col&255)/255.f,float(a)/256.f}});
        });
        if(!orbitInk.empty()) {
            if(!orbitBuffer.upload(*this,orbitInk)) return false;
            ctx->VSSetShaderResources(2,1,orbitBuffer.resource.GetAddressOf());
            ctx->PSSetShaderResources(2,1,orbitBuffer.resource.GetAddressOf());
            ctx->OMSetBlendState(blendState.Get(),nullptr,0xffffffff);
            draw(2,UINT(orbitInk.size()));
        }
        if(ink && !overlay(ink->hud)) return false;
        return !swap || SUCCEEDED(swap->Present(1,0));
    }
    bool render(int w,int h,const Camera& cam,ScaleMode mode,int dpi,const Sun& sun,double threshold=1.1,
                const probe::Overlay* ink=nullptr) {
        if(!ctx || !resize(w,h)) return false;
        if(surveyVersion!=activeSection.revision || oldThreshold!=threshold || previous.x!=cam.x || previous.span!=cam.span || previous.shift!=cam.shift) {
            const auto v=mesh.project(cam);
            const double reference=(radius+v.ground*(1.-smooth(cam.span/500000.)))*v.scale;
            data={float(w),float(h),float(v.scale),float(cam.span),float(v.cy),float(v.orbital),
                  float(reference),float(v.cy-(radius+v.ground)*v.scale),0,
                  float(fmax(1.,round(.012*v.scale))),{}};
            edges.resize(w);
            for(int i=0;i<w;++i) edges[i]={float(mesh.edge[i].top),float(mesh.edge[i].bottom)};
            stones.clear();
            casters.clear();
            if(cam.span<h*.5) {
                Ground(mesh,cam).stones(&cache,threshold,[&](const Stone& s){
                    casters.push_back(s);
                    stones.push_back({{float(s.cx),float(s.cy),float(s.size),float(s.height),
                        float(s.slope),float(s.peak),float(s.shoulder),float(s.bevel),
                        float(s.opacity),float(s.chip),float(s.ledge),float(s.foot),
                        float(int(s.type)+(s.inside?4:0)),float(s.notch),float(s.cut),float(s.extent)}});
                });
            }
            if(!edgeBuffer.upload(*this,edges) || !stoneBuffer.upload(*this,stones)) return false;
            surveyVersion=activeSection.revision;
            previous=cam;
            oldThreshold=threshold;
            ++builds;
        }
        if(gridSpan!=cam.span || gridDpi!=dpi || gridMode!=mode) {
            marks.clear();
            scaleRects(mesh,cam,mode,dpi,[&](int x,int y,int width,int height,Pixel col,unsigned a){
                if(width>0 && height>0) marks.push_back({{float(x),float(y),float(x+width),float(y+height),
                    float(col>>16)/255.f,float((col>>8)&255)/255.f,float(col&255)/255.f,float(a)/256.f}});
            });
            if(!markBuffer.upload(*this,marks)) return false;
            gridDpi=dpi; gridSpan=cam.span; gridMode=mode;
        }
        lighting(mesh,cam,sun,lights,casters);
        if(!lightBuffer.upload(*this,lights)) return false;
        bind(w,h);
        ID3D11ShaderResourceView* input[]={edgeBuffer.resource.Get(),stoneBuffer.resource.Get(),markBuffer.resource.Get(),lightBuffer.resource.Get()};
        ctx->VSSetShaderResources(0,4,input);
        ctx->PSSetShaderResources(0,4,input);
        ctx->OMSetBlendState(nullptr,nullptr,0xffffffff);
        draw(0,1);
        ctx->OMSetBlendState(blendState.Get(),nullptr,0xffffffff);
        draw(1,UINT(stones.size()));
        if(ink && !ink->layer.empty()) {
            if(!overlay(ink->layer,ink->revision)) return false;
            ctx->VSSetShaderResources(2,1,markBuffer.resource.GetAddressOf());
            ctx->PSSetShaderResources(2,1,markBuffer.resource.GetAddressOf());
        }
        draw(2,UINT(marks.size()));
        if(ink && !overlay(ink->hud)) return false;
        return !swap || SUCCEEDED(swap->Present(1,0));
    }

    bool readback(Surface& frame) {
        if(!target || !frame.resize(mesh.w,mesh.h)) return false;
        D3D11_TEXTURE2D_DESC d{};
        target->GetDesc(&d);
        d.Usage=D3D11_USAGE_STAGING;
        d.CPUAccessFlags=D3D11_CPU_ACCESS_READ;
        d.BindFlags=0;
        ComPtr<ID3D11Texture2D> copy;
        if(FAILED(device->CreateTexture2D(&d,nullptr,&copy))) return false;
        ctx->CopyResource(copy.Get(),target.Get());
        D3D11_MAPPED_SUBRESOURCE mapped{};
        if(FAILED(ctx->Map(copy.Get(),0,D3D11_MAP_READ,0,&mapped))) return false;
        for(int i=0;i<mesh.h;++i)
            memcpy(frame.pixels+size_t(i)*mesh.w,static_cast<BYTE*>(mapped.pData)+size_t(i)*mapped.RowPitch,
                   sizeof(Pixel)*mesh.w);
        ctx->Unmap(copy.Get(),0);
        return true;
    }
};
} // namespace mars
