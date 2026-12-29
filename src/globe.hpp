#pragma once
#include "terrain.hpp"
#include <vector>
#include <cstdio>

namespace mars {
struct Material { float east,north,tone,elevation; };
struct Atlas {
    static constexpr int w=1440,h=720;
    std::vector<int16_t> samples;
    std::vector<Material> material;
    short section[count]{};

    int idx(int x,int y) const {
        return (y<0?0:y>=h?h-1:y)*w+(x<0?x+w:x>=w?x-w:x);
    }
    double get(int x,int y) const { return samples[idx(x,y)]; }
    bool load() {
        samples.resize(w*h);
#ifdef _WIN32
        auto data=FindResourceW(nullptr,MAKEINTRESOURCEW(101),MAKEINTRESOURCEW(10));
        if(!data || SizeofResource(nullptr,data)!=w*h*2) return false;
        const void* p=LockResource(LoadResource(nullptr,data));
        if(!p) return false;
        memcpy(samples.data(),p,w*h*2);
#else
        auto f=std::fopen("src/mola.bin","rb");
        if(!f) return false;
        const auto n=std::fread(samples.data(),2,w*h,f);
        std::fclose(f);
        if(n!=w*h) return false;
#endif
        // Derive slopes and a restrained reflectance proxy from measured
        // elevation. No satellite colour image is implied. The slopes are
        // enhanced for relief legibility at orbital scale.
        material.resize(w*h);
        for(int y=0;y<h;++y) {
            double parallel=fmax(.115,sin((y+.5)*tau/w));
            for(int x=0;x<w;++x) {
                double z=get(x,y);
                double dx=(get(x+1,y)-get(x-1,y))/(2.*length/w*parallel);
                double dy=(get(x,y-1)-get(x,y+1))/(2.*length/w);
                double rim=z-.25*(get(x-3,y)+get(x+3,y)+get(x,y+3)+get(x,y-3));
                double broad=z-.25*(get(x-14,y)+get(x+14,y)+get(x,y+14)+get(x,y-14));
                double tone=.86+.19*tanh(z/3500.)+.12*tanh(rim/310.)+.14*tanh(broad/1200.);
                material[idx(x,y)]={float(clamp(dx*8.,-1.6,1.6)),float(clamp(dy*8.,-1.6,1.6)),
                                    float(tone),float(z*.001)};
            }
        }
        return true;
    }
    struct Cell { int i,j; double u,v; };
    static Cell cell(double lon,double lat) {
        double x=positive(lon)*w/tau-.5, y=h*.5-lat*w/tau-.5;
        return {int(floor(x)),int(floor(y)),x-floor(x),y-floor(y)};
    }
    double elevation(double lon,double lat) const {
        auto [i,j,u,v]=cell(lon,lat);
        return (1.-v)*((1.-u)*get(i,j)+u*get(i+1,j))+
                    v*((1.-u)*get(i,j+1)+u*get(i+1,j+1));
    }
    Material sample(Vec p) const {
        auto [i,j,u,v]=cell(p.longitude(),p.latitude());
        auto lerp=[](Material a,Material b,float k) {
            return Material{a.east+k*(b.east-a.east),a.north+k*(b.north-a.north),
                          a.tone+k*(b.tone-a.tone),a.elevation+k*(b.elevation-a.elevation)};
        };
        return lerp(lerp(material[idx(i,j)],material[idx(i+1,j)],float(u)),
                    lerp(material[idx(i,j+1)],material[idx(i+1,j+1)],float(u)),float(v));
    }
    void select(double longitude) {
        if(surveyLon==longitude) return;
        surveyLon=longitude;
        ++surveyId;
        if(longitude<0) { survey=heights; return; }
        const Track track(longitude);
        for(int i=0;i<count;++i) {
            const Vec p=track.at(i*step);
            section[i]=short(round(elevation(p.longitude(),p.latitude())));
        }
        survey=section;
    }
};
inline Atlas atlas;

inline Pixel pack(double r,double g,double b) {
    return (Pixel(saturate(r)*255+.5)<<16)|(Pixel(saturate(g)*255+.5)<<8)|Pixel(saturate(b)*255+.5);
}
inline Pixel globeColour(Vec p,double mu,const Sun& sun) {
    const auto m=atlas.sample(p);
    const double axial=fmax(.00001,sqrt(p.x*p.x+p.y*p.y));
    const Vec east{-p.y/axial,p.x/axial,0.},north{-p.z*p.x/axial,-p.z*p.y/axial,axial};
    const double light=p.dot(sun.dir);
    const double local=(light-m.east*east.dot(sun.dir)-m.north*north.dot(sun.dir))/
                        sqrt(1.+m.east*m.east+m.north*m.north);
    const double direct=fmax(0.,local)*smooth((light+.014)/.07);
    const double dust=smooth((light+.11)/.34);
    const double power=sqrt((.63*direct+.37*direct/(mu+direct+.04)+.034*dust)*sun.flux/590.);
    const double air=pow(1.-mu,3.)*dust;
    const double lat=p.latitude()/deg;
    const double winter=-sin(sun.ls-.32)*(lat>0 ? 1. : -1.);
    // A seasonal frost mask for visual context, not a volatile mass budget.
    const double plateau=lat>0 ? m.elevation+3.75 : m.elevation-3.25;
    const double permanent=smooth((fabs(lat)-77.)/5.)*smooth(.57+plateau*1.35+1.6*(m.tone-.85));
    const double frost=fmax(permanent,smooth((fabs(lat)-77.+10.*winter+.62*plateau+5.*(m.tone-.9))/6.));
    const double base=m.tone*(1.-frost);
    return pack(.015+power*(base*.98+frost*.95)+.19*air,
                .019+power*(base*.594+frost*.93)+.145*air,
                .026+power*(base*.385+frost*.87)+.12*air);
}
inline void drawGlobe(Surface& frame,const Orbit& orbit,double seconds) {
    const GlobeView view(orbit,seconds,frame.w,frame.h);
    const Sun sun(seconds);
    for(int y=0;y<frame.h;++y) {
        auto row=frame.pixels+size_t(y)*frame.w;
        const double v=(view.cy-y-.5)/view.r;
        for(int x=0;x<frame.w;++x) {
            const double u=(x+.5-view.cx)/view.r;
            double zz=1.-u*u-v*v;
            constexpr Pixel space=0x030507;
            if(zz<0) { row[x]=space; continue; }
            double mu=sqrt(zz);
            Vec p=view.right*u+view.up*v+view.front*mu;
            auto col=globeColour(p,mu,sun);
            row[x]=mix(space,col,zz*view.r*.5);
        }
    }
}
} // namespace mars
