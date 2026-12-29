#include "../src/ground.hpp"
#include <cassert>
#include <cstdio>

using namespace mars;

int main() {
    Surface a,b;
    constexpr int w=960,h=540;
    const bool ready=a.resize(w,h) && b.resize(w,h);
    if(!ready) return 1;
    Camera c;
    c.span=1;
    drawLandscape(a,c);
    b.draw(c);
    int above=0, below=0;
    for(int i=0;i<w;++i) {
        for(int j=0;j<h;++j) {
            if(a.pixels[j*w+i]==b.pixels[j*w+i]) continue;
            if(j+1<b.edge[i].top) ++above;
            if(j>b.edge[i].top) ++below;
        }
    }
    assert(above>100 && below>100);

    // Neither the sequence of visited positions nor the zoom history is a seed.
    Camera saved=c;
    c.pan(w,30,h);
    c.zoom(1e7,.3,w,h);
    drawLandscape(b,c);
    c=saved;
    drawLandscape(b,c);
    assert(!memcmp(a.pixels,b.pixels,w*h*sizeof(Pixel)));

    // Changing the width reveals more of the same view at constant scale.
    if(!b.resize(w+400,h)) return 1;
    drawLandscape(b,c);
    for(int j=0;j<h;++j) {
        // The rim uses a slope probe a few pixels either side of the column.
        assert(!memcmp(a.pixels+j*w+10,b.pixels+j*b.w+210,(w-20)*sizeof(Pixel)));
    }

    // A close-up centred on the seam must show the same stones on both laps.
    if(!b.resize(w,h)) return 1;
    c.x=0;
    drawLandscape(a,c);
    c.x=length;
    drawLandscape(b,c);
    int different=0;
    for(int i=0;i<w*h;++i) different+=a.pixels[i]!=b.pixels[i];
    assert(different<20); // subpixel rounding at offsets of 21,338 km
    c.pan(-w,0,h);
    assert(c.x>0 && c.x<2);

    // A rock under the cursor should remain there during a series of zooms.
    c.x=start;
    c.span=8;
    const double focus=.65;
    const double point=c.x+focus*c.span*c.localFactor();
    for(int i=0;i<12;++i) c.zoom(1./Camera::wheelStep,focus,w,h);
    assert(c.span==1.);
    assert(fabs((point-c.x)/c.localFactor()/c.span-focus)*h<.01);
    printf("Close-up, resize, cursor and seam checks passed (%d rounded pixels).\n",different);
}
