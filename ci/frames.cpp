// Render with the game's camera, terrain and scale code, without desktop capture.
#define NOMINMAX
#include <windows.h>
#include <algorithm>
using std::min;
using std::max;
#include <gdiplus.h>
#undef min
#undef max
#include <cstdio>
#include "../src/d3d.hpp"

int main() {
    Gdiplus::GdiplusStartupInput input;
    ULONG_PTR token=0;
    if(Gdiplus::GdiplusStartup(&token,&input,nullptr)!=Gdiplus::Ok) return 1;
    // Windows GDI+ PNG encoder.
    const CLSID png={0x557cf406,0x1a04,0x11d3,{0x9a,0x73,0,0,0xf8,0x1e,0xf3,0x2e}};
    using namespace mars;
    Camera camera;
    Surface view,reference;
    DirectRenderer gpu;
    if(!gpu.init(nullptr,D3D_DRIVER_TYPE_WARP)) {
        std::puts("Could not start Direct3D 11 WARP");
        return 4;
    }
    struct Scene { const wchar_t* name; int width,height; double span; ScaleMode mode; };
    const Scene scenes[]={
        {L"planet.png",1280,720,camera.maxSpan(1280,720),ScaleMode::ruler},
        {L"terrain.png",960,480,camera.span,ScaleMode::grid},
        {L"rocks.png",1280,720,10,ScaleMode::ruler},
        {L"closeup.png",1100,640,Camera::minSpan,ScaleMode::grid}
    };
    int result=0;
    for(const auto& scene:scenes) {
        if(!reference.resize(scene.width,scene.height)) { result=2; break; }
        camera.span=scene.span;
        drawLandscape(reference,camera);
        drawScale(reference,camera,scene.mode);
        if(!gpu.render(scene.width,scene.height,camera,ScaleMode::hidden,96)) return 5;
        const unsigned builds=gpu.builds;
        if(!gpu.render(scene.width,scene.height,camera,scene.mode,96) || gpu.builds!=builds ||
           !gpu.readback(view) || reference.w!=view.w || reference.h!=view.h) return 6;
        // Allow subpixel coverage and UNORM rounding. Check the rock band and
        // overlay against the software reference, not just for non-blank PNGs.
        double error=0;
        int outliers=0;
        const int area=view.w*view.h;
        for(int i=0;i<area;++i) {
            int worst=0;
            for(int bit=0;bit<24;bit+=8) {
                int delta=abs(int((view.pixels[i]>>bit)&255)-int((reference.pixels[i]>>bit)&255));
                error+=delta;
                worst=std::max(worst,delta);
            }
            if(worst>12) ++outliers;
        }
        error/=3.*area;
        std::printf("D3D11 WARP vs CPU: mean %.4f, %d/%d pixels above 12 levels.\n",error,outliers,area);
        // The left end of the ruler must be opaque even at orbital zoom.
        const Pixel origin=view.pixels[(view.h-24)*view.w+24]&0xffffff;
        if(origin!=0xfff6e5) { std::printf("Missing ruler: %x\n",origin); result=9; }
        if(error>1.8 || outliers>area/500) result=7;
        Gdiplus::Bitmap frame(view.w,view.h,view.w*4,PixelFormat32bppRGB,
                              reinterpret_cast<BYTE*>(view.pixels));
        if(frame.Save(scene.name,&png,nullptr)!=Gdiplus::Ok) { result=3; break; }
        std::printf("%ls %dx%d\n",scene.name,view.w,view.h);
    }
    if(!result && (!gpu.cache.misses || gpu.builds!=4)) result=8;
    Gdiplus::GdiplusShutdown(token);
    return result;
}
