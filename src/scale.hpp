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
    int metres;
    double pixels;
    int divisions;

    bool kilometres() const { return metres>=1000; }
    int value() const { return kilometres() ? metres/1000 : metres; }
};

// Use the very same orthographic scale as Surface::draw. Keep the unrounded
// spacing for the grid so rounding errors never accumulate across the window.
inline ScaleBar scaleBar(const Camera& camera, int w, int h, int ui) {
    const double limit=fmin(236.*ui, w*.62)*camera.span/h;
    int step=1;
    while(step*10<=limit) step*=10;
    const int multiplier=step*5<=limit ? 5 : step*2<=limit ? 2 : 1;
    const int metres=multiplier*step;
    return {metres, metres*(h/camera.span), multiplier==5 ? 5 : 4};
}

inline void drawScale(Surface& view, const Camera& camera, ScaleMode mode, int dpi=96) {
    if(mode==ScaleMode::hidden || !view.pixels || view.w<180 || view.h<90) return;
    const int maxUI=int(fmin(view.w/360,view.h/200));
    const int ui=int(fmax(1,fmin((dpi+48)/96,maxUI)));
    const auto bar=scaleBar(camera,view.w,view.h,ui);
    const int left=24*ui, y=view.h-24*ui, right=left+int(bar.pixels+.5);
    if(right>=view.w-ui) return;
    auto fill=[&](int x,int top,int width,int height,Pixel color,unsigned alpha) {
        for(int j=top;j<top+height;++j) {
            if(j<0 || j>=view.h) continue;
            Pixel* row=view.pixels+size_t(j)*view.w;
            for(int i=x;i<x+width;++i)
                if(i>=0 && i<view.w) row[i]=blend(row[i],color,alpha);
        }
    };
    constexpr Pixel ink=0xfff6e5, shadow=0x1e100d;
    if(mode==ScaleMode::grid) {
        for(int i=0;;++i) {
            int x=left+int(i*bar.pixels+.5);
            if(x>=view.w) break;
            // Leave a gap behind both labels above the ruler.
            if(i<2) {
                fill(x,0,ui,y-36*ui,ink,39);
                fill(x,y,ui,view.h-y,ink,39);
            } else fill(x,0,ui,view.h,ink,39);
        }
        for(int i=0;;++i) {
            int row=y-int(i*bar.pixels+.5);
            if(row<0) break;
            fill(0,row,view.w,ui,ink,39);
        }
    }

    // The 1-2-5 series needs just four digits plus the Cyrillic units м and км.
    // Draw these 9 x 13 glyphs into the same buffer as the terrain.
    static constexpr char glyphs[][60]={
        // 0         1         2         5         к         м
        "  +###+  |   .##   |  +###+  | ####### |         |         ",
        " +#####+ |  .###   | +#####+ | ####### |         |         ",
        ".##. .##.| +####   |.##. .##.| ##      |         |         ",
        "+#.   .#+| #+ ##   | +    .##| ##      |##    ## |##     ##",
        "##     ##| .  ##   |       ##| ##.+++  |##   ##. |##+   +##",
        "##     ##|    ##   |      +#.| ######+ |##  ##.  |###. .###",
        "##     ##|    ##   |     +## | ##+..##+|##.##.   |###+ +###",
        "##     ##|    ##   |    +##. |  .    ##|####+    |##.#.#.##",
        "##     ##|    ##   |   +##.  |       ##|####+    |## +#+ ##",
        "+#.   .#+|    ##   |  +##.   |       ##|##.##.   |## .#. ##",
        ".##. .##.|    ##   | +##.    |.##. .##+|##  ##.  |##     ##",
        " +#####+ | ####### |.#######.| +#####+ |##   ##. |##     ##",
        "  +###+  | ####### |#########|  +###+  |##    ##.|##     ##",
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
    int x=right-8*ui;
    glyph(x,5);
    if(bar.kilometres()) { x-=11*ui; glyph(x,4); }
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
} // namespace mars
