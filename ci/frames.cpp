// Render with the game's camera, terrain and scale code, without desktop capture.
#include <windows.h>
#include <gdiplus.h>
#undef min
#undef max
#include <cstdio>
#include "../src/ground.hpp"
#include "../src/scale.hpp"

int main() {
    Gdiplus::GdiplusStartupInput input;
    ULONG_PTR token=0;
    if(Gdiplus::GdiplusStartup(&token,&input,nullptr)!=Gdiplus::Ok) return 1;
    // Windows GDI+ PNG encoder.
    const CLSID png={0x557cf406,0x1a04,0x11d3,{0x9a,0x73,0,0,0xf8,0x1e,0xf3,0x2e}};
    using namespace mars;
    Camera camera;
    Surface view;
    struct Scene { const wchar_t* name; int width,height; double span; ScaleMode mode; };
    const Scene scenes[]={
        {L"planet.png",1280,720,camera.maxSpan(1280,720),ScaleMode::ruler},
        {L"terrain.png",960,480,camera.span,ScaleMode::grid},
        {L"rocks.png",1280,720,10,ScaleMode::ruler},
        {L"closeup.png",1100,640,Camera::minSpan,ScaleMode::grid}
    };
    int result=0;
    for(const auto& scene:scenes) {
        if(!view.resize(scene.width,scene.height)) { result=2; break; }
        camera.span=scene.span;
        drawLandscape(view,camera);
        drawScale(view,camera,scene.mode);
        Gdiplus::Bitmap frame(view.w,view.h,view.w*4,PixelFormat32bppRGB,
                              reinterpret_cast<BYTE*>(view.pixels));
        if(frame.Save(scene.name,&png,nullptr)!=Gdiplus::Ok) { result=3; break; }
        std::printf("%ls %dx%d\n",scene.name,view.w,view.h);
    }
    Gdiplus::GdiplusShutdown(token);
    return result;
}
