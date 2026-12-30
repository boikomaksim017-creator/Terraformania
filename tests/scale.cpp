#include "../src/view/scale.hpp"
#include <cassert>
#include <cstdio>

using namespace mars;

int main() {
    Camera camera;
    ScaleBar home=scaleBar(camera,1280,720,1);
    assert(home.kilometres() && home.value()==5 && home.pixels==200);
    assert(home.divisions==5);
    camera.zoom(.01,0,1280,720);
    ScaleBar close=scaleBar(camera,1280,720,1);
    assert(!close.kilometres() && close.value()==50 && close.pixels==200);
    camera.pan(150,90,720);
    assert(scaleBar(camera,1280,720,1).pixels==close.pixels);
    // Fractional wheel deltas from a touchpad compose into the same step.
    double half=camera.wheelTarget(120,.5,1280,720);
    assert(fabs(camera.wheelTarget(half,.5,1280,720)-100.)<1e-10);
    assert(fabs(camera.wheelTarget(100,-1,1280,720)-120.)<1e-10);
    assert(camera.wheelTarget(18000,100,1280,720)==1.);
    assert(camera.wheelTarget(18000,-100,1280,720)==camera.maxSpan(1280,720));
    camera.zoom(.0001,0,1280,720);
    assert(camera.span==1.);
    camera.zoom(1e9,0,1280,720);
    assert(camera.span==2.45*radius);

    // Sample both limits, including portrait windows and fractional pixel sizes.
    struct Size { int w,h,ui; };
    const Size sizes[]={{384,260,1},{480,960,1},{1280,720,1},{3840,2160,2}};
    for(auto s:sizes) {
        const double maximum=camera.maxSpan(s.w,s.h);
        for(double span=1;;span=fmin(span*1.03,maximum)) {
            camera.span=span;
            const ScaleBar bar=scaleBar(camera,s.w,s.h,s.ui);
            assert(bar.pixels>0 && bar.pixels<=236*s.ui+1e-8);
            if(span>=10) assert(bar.pixels>=88*s.ui);
            if(span==1) assert(bar.centimetres() && bar.value()==10);
            assert(bar.value()*(bar.kilometres() ? 100000 : bar.centimetres() ? 1 : 100)==bar.cm);
            assert(fabs(round(bar.pixels)-bar.metres()*s.h/span)<=.500001);
            assert(bar.pixels/bar.divisions>=7.);
            int leading=bar.value();
            while(leading%10==0) leading/=10;
            assert(leading==1 || leading==2 || leading==5);
            if(span==maximum) break;
        }
    }

    Surface s;
    assert(s.resize(960,480));
    camera=Camera{};
    auto pixel=[&](int x,int y) { return s.pixels[y*s.w+x]; };
    auto mode=ScaleMode::ruler;
    auto render=[&] {
        memset(s.pixels,0,size_t(s.w)*s.h*sizeof(Pixel));
        drawScale(s,camera,mode);
    };
    render();
    assert(pixel(24,456) && pixel(157,456) && !pixel(24,100));
    mode=nextScaleMode(mode);
    render();
    // 5000 m = 133 1/3 px. Round each grid line independently.
    assert(pixel(24,100) && pixel(157,100) && pixel(291,100) && pixel(424,100));
    assert(!pixel(423,100) && pixel(80,323) && pixel(80,189));
    assert(!pixel(24,424) && !pixel(157,424)); // label clearance
    // Faint 1 km lines fall at the ruler ticks, between 5 km major lines.
    assert(pixel(51,100)>0 && pixel(51,100)<pixel(24,100));
    assert(pixel(320,429)>0 && pixel(320,429)<pixel(320,323));
    camera.span=1;
    render();
    assert(pixel(24,100)==pixel(72,100) && pixel(24,100)>pixel(34,100));
    assert(pixel(300,408)==pixel(300,360) && pixel(300,408)>pixel(300,398));
    mode=nextScaleMode(mode);
    render();
    for(int i=0;i<s.w*s.h;++i) assert(!s.pixels[i]);
    assert(nextScaleMode(mode)==ScaleMode::ruler);

    // At 2,000 km the label has four digits. Leave space next to zero
    // even on the smallest window, with Windows display scaling enabled.
    assert(s.resize(384,260));
    camera.span=5200000;
    assert(scaleBar(camera,s.w,s.h,1).value()==2000);
    memset(s.pixels,0,size_t(s.w)*s.h*sizeof(Pixel));
    drawScale(s,camera,ScaleMode::ruler,192);
    assert(pixel(24,206) && pixel(124,236));
    for(int y=206;y<219;++y)
        for(int x=29;x<35;++x) assert(!pixel(x,y));
    puts("Scale, grid, zoom and visibility checks passed.");
}
