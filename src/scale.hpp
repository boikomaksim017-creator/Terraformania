#pragma once
#include "terrain.hpp"

namespace mars {
enum class ScaleMode { ruler, grid, hidden };

inline ScaleMode nextScaleMode(ScaleMode mode) {
    if(mode==ScaleMode::ruler) return ScaleMode::grid;
    if(mode==ScaleMode::grid) return ScaleMode::hidden;
    return ScaleMode::ruler;
}

struct ScaleBar {
    int64_t cm;
    double pixels;
    int divisions;

    double metres() const { return cm*.01; }
    bool kilometres() const { return cm>=100000; }
    bool centimetres() const { return cm<100; }
    int value() const { return int(cm/(kilometres() ? 100000 : centimetres() ? 1 : 100)); }
};

// Use the very same orthographic scale as Surface::draw. Keep the unrounded
// spacing for the grid so rounding errors never accumulate across the window.
inline ScaleBar scaleBar(const Camera& camera, int w, int h, int ui) {
    const double pixelsPerMetre=h/camera.span;
    // At maximum zoom one major square is 10 cm, including on short windows.
    // Allow a shorter ruler on unusually narrow portrait displays.
    const double limit=fmin(w*.62, fmax(236.*ui, h*.1))/pixelsPerMetre;
    const double limitCm=100*fmin(limit, .10*camera.span*camera.span);
    int64_t decadeCm=1;
    while(decadeCm*10<=limitCm) decadeCm*=10;
    const int multiplier=decadeCm*5<=limitCm ? 5 : decadeCm*2<=limitCm ? 2 : 1;
    const int64_t cm=multiplier*decadeCm;
    const double pixels=cm*.01*pixelsPerMetre;
    int divisions=multiplier==2 ? 4 : 5;
    if(cm==10 && pixels>=90*ui) divisions=10;
    if(pixels<45*ui) divisions=2;
    return {cm,pixels,divisions};
}

// The reference renderer and the GPU consume exactly the same rectangles.
template<class Fill>
inline void scaleRects(const Surface& view, const Camera& camera, ScaleMode mode, int dpi, Fill fill) {
    if(mode==ScaleMode::hidden || view.w<180 || view.h<90) return;
    const int maxUI=int(fmin(view.w/360,view.h/200));
    const int ui=int(fmax(1,fmin((dpi+48)/96,maxUI)));
    const auto bar=scaleBar(camera,view.w,view.h,ui);
    const int left=24*ui, y=view.h-24*ui, right=left+int(bar.pixels+.5);
    if(right>=view.w-ui) return;
    constexpr Pixel ink=0xfff6e5, shadow=0x1e100d;
    if(mode==ScaleMode::grid) {
        const double pitch=bar.pixels/bar.divisions;
        const int minorAlpha=pitch<14*ui ? 10 : 16;
        const int majorAlpha=bar.pixels<60*ui ? 38 : 48;
        const int gap=y-36*ui;
        const int end=left+int(fmax(bar.pixels,52.*ui))+6*ui;
        for(int i=-int(left/pitch);;++i) {
            const int x=left+int(round(i*pitch));
            if(x>=view.w) break;
            const bool major=i%bar.divisions==0;
            const int width=major ? ui : 1, alpha=major ? majorAlpha : minorAlpha;
            if(x>=left-7*ui && x<=end) {
                fill(x,0,width,gap,ink,alpha);
                fill(x,y,width,view.h-y,ink,alpha);
            } else fill(x,0,width,view.h,ink,alpha);
        }
        for(int i=-int((view.h-1-y)/pitch);;++i) {
            const int row=y-int(round(i*pitch));
            if(row<0) break;
            const bool major=i%bar.divisions==0;
            const int startX=(row>=gap && row<y) ? end : 0;
            fill(startX,row,view.w-startX,major ? ui : 1,ink,major ? majorAlpha : minorAlpha);
        }
    }

    // The 1-2-5 series needs just four digits plus the Cyrillic units см, м, км.
    // Draw these 9 x 13 glyphs into the same buffer as the terrain.
    static constexpr char glyphs[][70]={
        // 0         1         2         5         к         м         с
        "  +###+  |   .##   |  +###+  | ####### |         |         |         ",
        " +#####+ |  .###   | +#####+ | ####### |         |         |         ",
        ".##. .##.| +####   |.##. .##.| ##      |         |         |         ",
        "+#.   .#+| #+ ##   | +    .##| ##      |##    ## |##     ##|  .+###+ ",
        "##     ##| .  ##   |       ##| ##.+++  |##   ##. |##+   +##| .######+",
        "##     ##|    ##   |      +#.| ######+ |##  ##.  |###. .###| ##.   +#",
        "##     ##|    ##   |     +## | ##+..##+|##.##.   |###+ +###|+#.      ",
        "##     ##|    ##   |    +##. |  .    ##|####+    |##.#.#.##|##       ",
        "##     ##|    ##   |   +##.  |       ##|####+    |## +#+ ##|##       ",
        "+#.   .#+|    ##   |  +##.   |       ##|##.##.   |## .#. ##|+#.      ",
        ".##. .##.|    ##   | +##.    |.##. .##+|##  ##.  |##     ##| ##.   +#",
        " +#####+ | ####### |.#######.| +#####+ |##   ##. |##     ##| .######+",
        "  +###+  | ####### |#########|  +###+  |##    ##.|##     ##|  .+###+ ",
    };
    const int labelY=y-30*ui;
    auto glyph=[&](int x,int index) {
        for(int row=0;row<13;++row) for(int col=0;col<9;++col) {
            char c=glyphs[row][index*10+col];
            if(c==' ') continue;
            unsigned a=c=='#' ? 256 : c=='+' ? 168 : 68;
            fill(x+col*ui,labelY+row*ui,ui,ui,ink,a);
        }
    };
    int digit=bar.value();
    int x=int(fmax(right-8*ui,left+38*ui));
    glyph(x,5);
    if(bar.kilometres()) { x-=11*ui; glyph(x,4); }
    if(bar.centimetres()) { x-=11*ui; glyph(x,6); }
    x-=17*ui;
    while(digit%10==0) { glyph(x,0); digit/=10; x-=11*ui; }
    glyph(x,digit==5 ? 3 : digit);
    if(x>=left+12*ui) glyph(left-4*ui,0);

    fill(left-ui,y-ui,right-left+4*ui,4*ui,shadow,94);
    fill(left,y,right-left+2*ui,2*ui,ink,256);
    for(int i=0;i<=bar.divisions;++i) {
        int tick=left+int(i*bar.pixels/bar.divisions+.5);
        int height=(i==0 || i==bar.divisions ? 10 : 5)*ui;
        fill(tick,y-height,2*ui,height,ink,256);
    }
}

inline void drawScale(Surface& view, const Camera& camera, ScaleMode mode, int dpi=96) {
    if(!view.pixels) return;
    auto fill=[&](int x,int top,int width,int height,Pixel color,unsigned alpha) {
        for(int j=top;j<top+height;++j) {
            if(j<0 || j>=view.h) continue;
            Pixel* row=view.pixels+size_t(j)*view.w;
            for(int i=x;i<x+width;++i)
                if(i>=0 && i<view.w) row[i]=blend(row[i],color,alpha);
        }
    };
    scaleRects(view,camera,mode,dpi,fill);
}
} // namespace mars
