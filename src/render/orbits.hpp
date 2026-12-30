#pragma once
#ifdef _WIN32
#ifndef NOMINMAX
#define NOMINMAX
#endif
#include <windows.h>
#endif
#include "../view/maps.hpp"
#include "../view/scale.hpp"
#include "satellite.hpp"
#include <cwchar>
#ifdef _WIN32
#include <map>
#endif

namespace mars {
struct Projection {
    double x,y,z;
    Projection(const GlobeView& g,Vec p) {
        x=g.cx+g.r*g.right.dot(p)/radius;
        y=g.cy-g.r*g.up.dot(p)/radius;
        z=g.front.dot(p);
    }
    bool hidden(const GlobeView& g) const {
        return z<0 && (x-g.cx)*(x-g.cx)+(y-g.cy)*(y-g.cy)<g.r*g.r;
    }
};
inline int pickMoon(const GlobeView& g,const Sky& sky,double x,double y) {
    double best=1.e30;
    int target=0;
    for(int i=0;i<2;++i) {
        const Projection p(g,sky.centre[i]);
        const double d=hypot(p.x-x,p.y-y);
        if(!p.hidden(g) && d<fmax(12.,g.r*moons[i].meanRadius/radius+2.) && d<best) {
            best=d; target=i+1;
        }
    }
    return target;
}

// Grayscale Windows glyphs as cached horizontal runs. Both backends use
// these same marks, including off-screen frames with no window or desktop.
#ifdef _WIN32
struct OrbitFont {
    struct Run { int x,y,w; unsigned alpha; };
    struct Glyph { int advance; std::vector<Run> runs; };
    std::map<wchar_t,Glyph> cache;
    HDC dc=CreateCompatibleDC(nullptr);
    HFONT font;
    HGDIOBJ old;
    explicit OrbitFont(int size) {
        font=CreateFontW(-size,0,0,0,FW_MEDIUM,FALSE,FALSE,FALSE,DEFAULT_CHARSET,
            OUT_TT_PRECIS,CLIP_DEFAULT_PRECIS,ANTIALIASED_QUALITY,DEFAULT_PITCH,L"Segoe UI");
        old=SelectObject(dc,font);
    }
    ~OrbitFont() { SelectObject(dc,old); DeleteObject(font); DeleteDC(dc); }
    const Glyph& letter(wchar_t c) {
        auto [it,added]=cache.try_emplace(c);
        auto& glyph=it->second;
        if(!added) return glyph;
        MAT2 identity{};
        identity.eM11.value=identity.eM22.value=1;
        GLYPHMETRICS m{};
        const DWORD size=GetGlyphOutlineW(dc,c,GGO_GRAY8_BITMAP,&m,0,nullptr,&identity);
        glyph.advance=m.gmCellIncX;
        if(size==GDI_ERROR || !size) return glyph;
        std::vector<BYTE> bytes(size);
        if(GetGlyphOutlineW(dc,c,GGO_GRAY8_BITMAP,&m,size,bytes.data(),&identity)==GDI_ERROR) return glyph;
        const int pitch=(int(m.gmBlackBoxX)+3)&~3;
        for(int y=0;y<int(m.gmBlackBoxY);++y) {
            auto row=bytes.data()+y*pitch;
            for(int x=0;x<int(m.gmBlackBoxX);) {
                int begin=x;
                BYTE value=row[x++];
                while(x<int(m.gmBlackBoxX) && row[x]==value) ++x;
                if(value) glyph.runs.push_back({begin+m.gmptGlyphOrigin.x,y-m.gmptGlyphOrigin.y,x-begin,4u*value});
            }
        }
        return glyph;
    }
};
#endif

template<class Fill>
inline void orbitMarks(const Surface& view,const Orbit& orbit,const Sun& sun,ScaleMode mode,Fill fill) {
    if(fields.chart!=Chart::natural) return;
    const GlobeView g(orbit,sun.time,view.w,view.h);
    const Sky sky(sun);
    const int w=view.w,h=view.h;
    const bool overview=!orbit.target && orbit.zoom<.55;
    const bool marks=mode!=ScaleMode::hidden && w>=340 && h>=210;
    constexpr Pixel ink=0xf5ebda,grey=0x9caeb8,amber=0xf6b578,aqua=0x81d1d1;
    auto label=[&](int x,int y,const wchar_t* value,Pixel colour,bool large=false) {
#ifdef _WIN32
        static OrbitFont regular(16),heading(22);
        auto& font=large?heading:regular;
        for(auto c=value;*c;++c) {
            const auto& glyph=font.letter(*c);
            for(const auto& r:glyph.runs)
                fill(x+r.x,y+r.y,r.w,1,colour,r.alpha);
            x+=glyph.advance;
        }
#else
        (void)x; (void)y; (void)value; (void)colour; (void)large;
#endif
    };
    auto dot=[&](double x,double y,Pixel colour,double alpha) {
        const int i=int(floor(x)),j=int(floor(y));
        for(int b=0;b<=1;++b) for(int a=0;a<=1;++a) {
            const double k=(1.-fabs(x-i-a))*(1.-fabs(y-j-b));
            const unsigned v=unsigned(saturate(alpha*k)*256.);
            if(v) fill(i+a,j+b,1,1,colour,v);
        }
    };
    auto ring=[&](double x,double y,double r,Pixel colour) {
        for(int k=0;k<64;++k) if(k%16>2)
            dot(x+r*cos(tau*k/64.),y+r*sin(tau*k/64.),colour,1.);
    };
    wchar_t text[150]{};
    if(overview) {
        // Sparse inertial star directions, purely illustrative background.
        for(unsigned j=0;j<3200;++j) {
            Vec p=radial(tau*Impact::draw(j,331)-spin(sun.time),asin(2.*Impact::draw(j,551)-1.));
            const double z=g.front.dot(p);
            if(z<.3) continue;
            const double x=g.right.dot(p)*h/z,y=-g.up.dot(p)*h/z;
            if(fabs(x)>=g.cx || fabs(y)>=g.cy || x*x+y*y<(g.r+2.)*(g.r+2.)) continue;
            dot(g.cx+x,g.cy+y,grey,.18+.78*pow(Impact::draw(j,130),4.));
        }
    }
    if(overview && marks) {
        for(int i=1;i>=0;--i) {
            const auto& m=moons[i];
            const int n=int(ceil(1.5*tau*g.r*m.a/radius));
            for(int j=0;j<n;++j) {
                const Projection p(g,m.point(tau*j/n,sun.time));
                if(p.x<0 || p.y<0 || p.x>=w || p.y>=h || p.hidden(g)) continue;
                if(p.z<0 && j%14>8) continue;
                dot(p.x,p.y,i?aqua:amber,p.z<0?.29:.46);
            }
        }
    }
    if(!orbit.target) {
        // Paint distant bodies before near ones, with exact occultation at
        // the limb. Subpixel coverage is proportional to projected area.
        int priorX=-500,priorY=-500;
        const int farther=g.front.dot(sky.centre[0])<g.front.dot(sky.centre[1]) ? 0 : 1;
        for(int index=0;index<2;++index) {
            const int i=index^farther;
            const auto& m=moons[i];
            const Projection p(g,sky.centre[i]);
            const double r=g.r*m.meanRadius/radius;
            if(p.x<-r || p.y<-r || p.x>w+r || p.y>h+r) continue;
            const double gain=sky.light(i)*sun.flux/590.;
            const Pixel colour=i?aqua:amber;
            if(r<.5) {
                if(!p.hidden(g)) dot(p.x-.5,p.y-.5,ink,3.141593*r*r*gain*.5*(1.+g.front.dot(sun.dir)));
            } else {
                for(int y=int(p.y-r-1);y<=p.y+r+1;++y) for(int x=int(p.x-r-1);x<=p.x+r+1;++x) {
                    const double u=(x+.5-p.x)/r,v=(p.y-y-.5)/r;
                    const double a=saturate(.5+r*(1.-hypot(u,v)));
                    if(!a || (p.z<0 && hypot(x+.5-g.cx,y+.5-g.cy)<g.r)) continue;
                    const Vec n=g.right*u+g.up*v+g.front*sqrt(fmax(0.,1.-u*u-v*v));
                    const double power=.036+.72*sqrt(gain*fmax(0.,n.dot(sun.dir)));
                    fill(x,y,1,1,mix(0,ink,power),unsigned(256*a));
                }
            }
            if(overview && marks && !p.hidden(g)) {
                ring(p.x,p.y,8.,colour);
                // Place the label outward from the planet. Try the opposite
                // quadrant near an edge, at conjunction or over the legend.
                int x=0,y=0;
                for(int attempt=0;attempt<4;++attempt) {
                    const bool left=(p.x<g.cx)!=bool(attempt&2);
                    const bool above=(p.y<g.cy)!=bool(attempt&1);
                    const int u=int(clamp(p.x+(left?-158.:16.),10.,w-153.));
                    const int v=int(clamp(p.y+(above?-36.:34.),30.,h-30.));
                    const double dx=clamp(g.cx,u-6,u+149)-g.cx;
                    const double dy=clamp(g.cy,v-23,v+28)-g.cy;
                    if(dx*dx+dy*dy<(g.r+4.)*(g.r+4.)) continue;
                    if(abs(u-priorX)<156 && abs(v-priorY)<56) continue;
                    if((u<250 && (v<92 || v>h-91)) ||
                       (w>=760 && u+147>w-360 && (v<112 || v>h-71))) continue;
                    x=u; y=v; break;
                }
                if(!x) continue;
                priorX=x; priorY=y;
                label(x,y,m.name,colour,true);
                std::swprintf(text,150,L"%.0f км  ·  %.2f ч",sqrt(sky.centre[i].dot(sky.centre[i]))*.001,m.period/3600.);
                label(x,y+21,text,ink);
            }
        }
    }
    if(!marks) return;
    if(orbit.target || overview || orbit.zoom>4.) {
        Camera scale;
        scale.span=orbit.target ? h/MoonView(orbit,sun,w,h).scale : h*radius/g.r;
        scaleRects(view,scale,mode,96,fill);
    }
    if(overview) {
        label(24,36,L"Орбиты Марса",ink,true);
        label(24,61,L"От центра планеты  ·  период",grey);
        if(w>=760) {
            std::swprintf(text,150,L"Солнечный ветер  ×%.2f",windFactor(sun));
            label(w-230,33,text,amber);
            std::swprintf(text,150,L"Утечка  %.3f кг/с",escapeRate(sun));
            label(w-230,56,text,ink);
            std::swprintf(text,150,L"Потеряно  %.0f кг",fields.history.escaped);
            label(w-230,79,text,grey);
            label(w-353,h-25,L"P   Спутники      E   Затмение      B   Падение",ink);
        }
    } else if(orbit.target) {
        const int i=orbit.target-1;
        const auto& m=moons[i];
        const double km=sqrt(sky.centre[i].dot(sky.centre[i]))*.001;
        label(24,36,m.name,i?aqua:amber,true);
        std::swprintf(text,150,L"%.1f × %.1f × %.1f км",.002*m.axes.x,.002*m.axes.y,.002*m.axes.z);
        label(24,62,text,ink);
        std::swprintf(text,150,L"Высота  %.0f км",km-radius*.001);
        label(24,85,text,grey);
        if(sky.light(i)<.999) label(24,108,L"В тени Марса",amber);
        if(w>=660) label(w-311,h-25,L"P   Сменить спутник      O   Орбиты",ink);
    } else if(orbit.zoom>4.) {
        // Telescopic view from the centre of the frame. Both discs use
        // the same angular scale, independent of the globe's map scale.
        const Vec east=unit(Vec{-sun.dir.y,sun.dir.x,0.}),north=cross(sun.dir,east);
        for(int i=0;i<2;++i) {
            const Vec ray=sky.centre[i]+g.front*(-radius);
            const double z=ray.dot(sun.dir);
            if(z<=0 || g.front.dot(sun.dir)<=0) continue;
            const double u=ray.dot(east)/(z*sky.slope),v=-ray.dot(north)/(z*sky.slope);
            if(u*u+v*v>6.25) continue;
            const double size=moons[i].meanRadius/(z*sky.slope);
            const int r=std::min(57,h/9),cx=r+28,cy=r+53;
            fill(12,12,2*r+60,2*r+89,0x0c1219,232);
            label(25,36,moons[i].name,ink);
            auto disc=[&](double x,double y,double rad,Pixel c) {
                for(int k=int(ceil(y-rad));k<=y+rad;++k) {
                    const int dx=int(sqrt(fmax(0.,rad*rad-(y-k)*(y-k))));
                    fill(int(x)-dx,k,2*dx+1,1,c,256);
                }
            };
            disc(cx,cy,r,0xffdc92);
            if(hypot(u,v)<1.+size) {
                for(int k=-r;k<=r;++k) {
                    const double a=r*r*size*size-(k-r*v)*(k-r*v);
                    if(a<0.) continue;
                    const int edge=int(sqrt(double(r*r-k*k)));
                    const int x=std::max(-edge,int(ceil(r*u-sqrt(a))));
                    const int end=std::min(edge,int(floor(r*u+sqrt(a))));
                    if(end>=x) fill(cx+x,cy+k,end-x+1,1,0x191a1d,256);
                }
            }
            std::swprintf(text,150,L"Закрыто  %.1f %%",100.*(1.-sky.transmission(g.front)));
            label(24,cy+r+26,text,ink);
            ring(g.cx,g.cy,10.,ink);
            break;
        }
    }
}
} // namespace mars
