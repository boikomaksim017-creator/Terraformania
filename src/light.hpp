#pragma once
#include "maps.hpp"
#include <vector>

namespace mars {
struct Light {
    float surface,soil,sky,twilight;
    float water,dry,burial,pad;
};

// Project the 3D solar vector onto the vertical plane of the section.
// March away from the Sun to test each column against the upstream skyline.
inline void lighting(const Surface& view,const Camera& cam,const Sun& sun,std::vector<Light>& out) {
    const Track track(surveyLon);
    const double up=track.at(cam.x).dot(sun.dir),along=track.tangentAt(cam.x).dot(sun.dir);
    const double scale=view.h/cam.span;
    const int reach=int(fmax(1.,round(.012*scale)));
    const int dir=along>0 ? -1 : 1;
    const double rise=fmax(0.,up)/fmax(.0001,fabs(along));
    const double power=sqrt(sun.flux/590.);
    double horizon=1.e12;
    out.resize(view.w);
    for(int k=0;k<view.w;++k) {
        const int x=dir>0 ? k : view.w-1-k;
        const double a=asin(clamp((x+.5-view.w*.5)/(radius*scale),-1.,1.));
        const double altitude=up*cos(a)+along*sin(a);
        const double sky=smooth((altitude+.24)/.42);
        const double low=smooth((altitude+.17)/.19)*(1.-smooth(altitude/.24));
        const int l=x<reach ? 0 : x-reach,r=x+reach>=view.w ? view.w-1 : x+reach;
        const double slope=(view.edge[l].top-view.edge[r].top)/fmax(1.,r-l);
        const double incidence=(up-slope*along)/sqrt(1.+slope*slope);
        const double top=view.edge[x].top;
        const double visible=cam.span>1.e6 ? 1. : smooth((horizon-top+1.)/1.5);
        horizon=fmin(horizon,top)+rise;
        double ambient=.078+.26*sky;
        double lit=ambient+.76*power*visible*sqrt(fmax(0.,incidence))*smooth(altitude/.035);
        double soil=.085+.33*sky+.56*power*sqrt(fmax(0.,altitude));
        double air=.045+power*(.52*sky+.55*sqrt(fmax(0.,altitude)));
        const double toward=saturate(.45+along*(x/double(view.w)-.5)*1.1);
        const auto pos=track.at(cam.x+a*radius);
        const auto depth=fields.depth[cellIndex(pos.longitude(),pos.latitude())];
        const float burial=float(saturate((depth.dry+depth.water)*20.));
        out[x]={float(lit),float(soil),float(air),float(low*toward*toward*(1.-smooth(cam.span/100000.))),
                float(scale*depth.water),float(scale*depth.dry),burial,0};
    }
}
inline Pixel exposure(Pixel c,const Light& s,float depth) {
    const float r=float(c>>16),g=float((c>>8)&255),b=float(c&255);
    float red,green,blue;
    if(depth<0) {
        const float k=s.twilight;
        red=r*s.sky*(1.015f-.49f*k)+1+5*fmaxf(0,1-s.sky*4);
        green=g*s.sky*(1.18f+.13f*k)+3+9*fmaxf(0,1-s.sky*4);
        blue=b*s.sky*(1.28f+.77f*k)+6+32*k+17*fmaxf(0,1-s.sky*4);
    } else {
        const float light=s.surface+(s.soil-s.surface)*fminf(1,depth);
        red=r*light; green=g*light*1.04f+1; blue=b*light*1.10f+3;
    }
    return (Pixel(fminf(red+.5f,255))<<16)|(Pixel(fminf(green+.5f,255))<<8)|Pixel(fminf(blue+.5f,255));
}
// The thin lit surface needs a continuous gradient. Above and below it,
// cache a fixed-point exposure per column for the software renderer.
struct Gain {
    unsigned r,g,b,dr,dg,db;
    Pixel apply(Pixel c) const {
        unsigned cr=((c>>16)*r+dr)>>12;
        unsigned cg=(((c>>8)&255)*g+dg)>>12;
        unsigned cb=((c&255)*b+db)>>12;
        return ((cr>255 ? 255 : cr)<<16)|((cg>255 ? 255 : cg)<<8)|(cb>255 ? 255 : cb);
    }
};
inline void illuminate(Surface& view,const Camera& camera,const Sun& sun,std::vector<Light>& light) {
    lighting(view,camera,sun,light);
    const float inv=1.f/float(fmax(1.8,fmin(10.,view.h*.025/camera.span)));
    struct ExposureRange { Gain air,ground; int first,last,end; };
    std::vector<ExposureRange> columns(view.w);
    auto gain=[](float v){return unsigned(v*4096+.5f);};
    for(int x=0;x<view.w;++x) {
        const auto& s=light[x];
        float k=s.twilight, night=fmaxf(0,1-s.sky*4);
        const auto& e=view.edge[x];
        // MOLA describes the top surface. Ice replaces the upper material
        // down to its physical depth; CO2 rests on top of water ice.
        if(s.water+s.dry>0 && e.top<view.h && e.bottom>0) {
            const int a=int(fmax(0.,floor(e.top)));
            const int b=int(fmin(fmin(e.bottom,view.h),ceil(e.top+s.water+s.dry)));
            for(int y=a;y<b;++y) {
                double d=y-e.top;
                double amount=saturate(fmin(1.,s.water+s.dry-d)-fmax(0.,-d));
                double dry=saturate(fmin(1.,s.dry-d)-fmax(0.,-d));
                auto& p=view.pixels[size_t(y)*view.w+x];
                p=mix(p,mix(0x9ca6a8,0xe2ddd1,dry/fmax(.001,amount)),amount);
            }
        }
        columns[x]={{gain(s.sky*(1.015f-.49f*k)),gain(s.sky*(1.18f+.13f*k)),gain(s.sky*(1.28f+.77f*k)),
                     gain(1.5f+5*night),gain(3.5f+9*night),gain(6.5f+32*k+17*night)},
                    {gain(s.soil),gain(s.soil*1.04f),gain(s.soil*1.10f),2048,6144,14336},
                    int(ceil(e.top-.5)),int(ceil(e.top-.5+1./inv)),int(ceil(e.bottom-.5))};
    }
    for(int y=0;y<view.h;++y) {
        Pixel* row=view.pixels+size_t(y)*view.w;
        for(int x=0;x<view.w;++x) {
            const auto& c=columns[x];
            if(y<c.first || y>=c.end) row[x]=c.air.apply(row[x]);
            else if(y>=c.last) row[x]=c.ground.apply(row[x]);
            else row[x]=exposure(row[x],light[x],float(y+.5-view.edge[x].top)*inv);
        }
    }
}
} // namespace mars
