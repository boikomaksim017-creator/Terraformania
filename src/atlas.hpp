#pragma once
#ifdef _WIN32
#ifndef NOMINMAX
#define NOMINMAX
#endif
#include <windows.h>
#endif
#include "terrain.hpp"
#include "radiation.hpp"
#include <vector>
#include <cstdio>

namespace mars {
constexpr int iceW=360,iceH=84,iceSize=2*iceW*iceH;
struct Material { float east,north,tone,elevation; };
struct Atlas {
    static constexpr int w=1440,h=720;
    std::vector<int16_t> samples;
    std::vector<uint16_t> polar,inertia;
    std::vector<Material> material;
    short section[count]{};

    int idx(int x,int y) const {
        return (y<0?0:y>=h?h-1:y)*w+(x<0?x+w:x>=w?x-w:x);
    }
    double get(int x,int y) const { return samples[idx(x,y)]; }
    // Putzig TES. Zero marks no retrieval. Renormalise valid corner weights.
    double thermalInertia(double lon,double lat) const {
        auto [i,j,u,v]=cell(lon,lat);
        double sum=0.,area=0.;
        for(int y=0;y<2;++y) for(int x=0;x<2;++x) {
            double a=(x?u:1.-u)*(y?v:1.-v);
            double ti=inertia[idx(i+x,j+y)];
            if(ti>0.) { sum+=a*ti; area+=a; }
        }
        return area>0. ? sum/area : 0.;
    }
    bool load() {
        if(!ir::tables.load()) return false;
        samples.resize(w*h);
        polar.resize(iceSize);
        inertia.resize(w*h);
#ifdef _WIN32
        auto data=FindResourceW(nullptr,MAKEINTRESOURCEW(101),MAKEINTRESOURCEW(10));
        if(!data || SizeofResource(nullptr,data)!=w*h*2) return false;
        const void* p=LockResource(LoadResource(nullptr,data));
        if(!p) return false;
        memcpy(samples.data(),p,w*h*2);
        data=FindResourceW(nullptr,MAKEINTRESOURCEW(102),MAKEINTRESOURCEW(10));
        if(!data || SizeofResource(nullptr,data)!=iceSize*2) return false;
        p=LockResource(LoadResource(nullptr,data));
        if(!p) return false;
        memcpy(polar.data(),p,iceSize*2);
        data=FindResourceW(nullptr,MAKEINTRESOURCEW(103),MAKEINTRESOURCEW(10));
        if(!data || SizeofResource(nullptr,data)!=w*h*2) return false;
        p=LockResource(LoadResource(nullptr,data));
        if(!p) return false;
        memcpy(inertia.data(),p,w*h*2);
#else
        auto f=std::fopen("src/mola.bin","rb");
        if(!f) return false;
        const auto n=std::fread(samples.data(),2,w*h,f);
        std::fclose(f);
        if(n!=w*h) return false;
        f=std::fopen("src/polar.bin","rb");
        if(!f) return false;
        const auto m=std::fread(polar.data(),2,iceSize,f);
        std::fclose(f);
        if(m!=iceSize) return false;
        f=std::fopen("src/inertia.bin","rb");
        if(!f) return false;
        const auto ni=std::fread(inertia.data(),2,w*h,f);
        std::fclose(f);
        if(ni!=w*h) return false;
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
        selectCaves(longitude);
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

} // namespace mars
