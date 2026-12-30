#pragma once
#include "../view/maps.hpp"
#include "../view/gravel.hpp"
#include <vector>

namespace mars {
struct Stone {
    double cx,cy,size,height,slope,peak,shoulder,bevel,opacity,chip,ledge,foot;

    RockType type=RockType::basalt;
    double notch=.5,cut=0.,extent=.1;
    bool inside=false,buried=false;
    Pixel colour() const {
        constexpr Pixel colours[]={0x684338,0x966049,0x78483b,0x795044};
        return colours[int(type)];
    }
    // Rounded transitions between the chipped edge, crest and shoulder.
    // The light pass uses exactly the profile rasterised by both backends.
    double roof(double dx,double u,double shift) const {
        auto ramp=[](double t) { return t*(.55+.45*t*(3.-2.*t)); };
        double rise=u<chip ? ledge*ramp(u/chip) :
            u<peak ? ledge+(1.-ledge)*ramp((u-chip)/(peak-chip)) :
            u<shoulder ? 1.-(1.-bevel)*ramp((u-peak)/(shoulder-peak)) :
            bevel*ramp((1.-u)/(1.-shoulder));
        if(type==RockType::rounded) {
            const double arc=sqrt(fmax(0.,4.*u*(1.-u)));
            rise=(.62*arc+.38*rise)*(1.+(u-.5)*(peak-.4))*
                (1.-.55*cut*smooth(1.-fabs(u-notch)/extent));
        } else {
            const double fracture=saturate(1.-fabs(u-notch)/extent);
            rise*=1.-cut*fracture;
            if(type==RockType::breccia)
                rise*=1.-.24*saturate(1.-fabs(u-(1.-notch))/.085);
            if(type==RockType::layered) rise=.64*rise+.36*floor(5.*rise)/5.;
        }
        return cy+shift+slope*dx-height*(rise-.14);
    }
};
// Screen-space cuts are projected once per column for both renderers.
// A directly illuminated floor requires the solar ray to pass through the
// circular mouth in 3D, even if the ray points out of the plane of the cut.
struct CaveLight {
    float roof=0,bed=0,floorLight=0,rime=0;
    float opening=0,ambient=0,scale=0,wall=0;
    float roofRime=0,wallRime=0;
    Pixel colour(float y) const {
        const float gap=bed-roof;
        const float d=(y-roof)/gap;
        const float lip=fmaxf(0.f,1.f-(bed-y)/scale);
        const float arch=fmaxf(0.f,1.f-(y-roof)/scale)*(1.f-opening);
        const float k=ambient+opening*wall*(1.f-d)*(1.f-d);
        const Pixel stone=mix(0xb46a43,0xc3d3dc,lip>arch ? rime : roofRime);
        const Pixel rim=mix(0x140f11,stone,lip*floorLight+arch*ambient);
        return mix(rim,mix(0xbc7751,0xc3d3dc,wallRime),k*(1.f-lip));
    }
};
inline CaveLight caveLight(VoidSpan v,double top,double scale,const Sun& sun,double power,double sky) {
    if(v.id<0) return {};
    const auto& c=caverns()[v.id];
    const double up=c.site.dot(sun.dir);
    const double ray=v.floor/fmax(.001,up);
    const double entry=hypot(v.north+ray*c.north.dot(sun.dir),v.east+ray*c.east.dot(sun.dir));
    const double beam=c.sunlit(v,sun.dir) ? smooth((c.mouth-entry)/(.04*c.mouth))*sqrt(up)*power : 0.;
    const double diffuse=sky/(1.+(v.north*v.north+v.east*v.east)/(c.mouth*c.mouth));
    const int room=c.roomAt(v.north,v.east);
    const auto& air=fields.caves[v.id].zone[room];
    const auto& geometry=cave::plans()[v.id].room[room];
    auto cover=[&](int side) {
        return float(-expm1(-air.skin[side].ice/(.032*geometry.part[side].area)));
    };
    return {float(top+v.roof*scale),float(top+v.floor*scale),float(.09+.26*diffuse+.64*beam),
            cover(cave::Floor),float(1.-smooth(v.roof/(.22*c.depth))),
            float(.034+.17*diffuse),float(fmax(1.5,.018*c.depth*scale)),float(.48*sky),
            cover(cave::Ceiling),cover(cave::Wall)};
}
struct Light {
    float surface,soil,sky,twilight;
    float water,dry; // pixels from the top of the deposit to the mineral bed
    float horizon,interval,basal,fraction; // bedding origin, m/px, thickness, strain
    float rock,ambient;
    CaveLight cave{};
    float thickness() const { return water+dry; }
};

// The shadow falls only on the exposed surface of the section. Ground
// deeper than the illuminated rim keeps its cut-face shading.
inline void castStones(const Surface& view,const std::vector<Stone>& stones,
                       std::vector<Light>& out,double along,double up) {
    if(stones.empty() || up<=0. || fabs(along)<1.e-6) return;
    std::vector<double> roof(view.w,1.e12);
    for(const auto& s:stones) {
        if(s.inside || s.opacity<.5) continue; // buried fragments and subpixel gravel
        const int center=int(clamp(s.cx,0.,view.w-1.));
        const double cap=out[center].thickness();
        const int left=int(fmax(0.,ceil(s.cx-.5*s.size-.5)));
        const int right=int(fmin(view.w,ceil(s.cx+.5*s.size-.5)));
        for(int x=left;x<right;++x) {
            const double dx=x+.5-s.cx;
            const double y=s.roof(dx,saturate(.5+dx/s.size),cap);
            if(y<view.edge[x].top) roof[x]=fmin(roof[x],y);
        }
    }
    const int dir=along>0 ? -1 : 1;
    const double rise=up/fabs(along);
    double horizon=1.e12;
    for(int k=0;k<view.w;++k) {
        const int x=dir>0 ? k : view.w-1-k;
        auto& light=out[x];
        // Sample before adding this column so a stone cannot shadow its
        // own footprint from directly overhead. Leave skylight intact.
        const double visible=smooth((horizon-view.edge[x].top+1.)/1.5);
        light.surface=float(light.ambient+(light.surface-light.ambient)*visible);
        horizon=fmin(horizon,roof[x])+rise;
    }
}
// Project the 3D solar vector onto the vertical plane of the section.
// March away from the Sun to test each column against the upstream skyline.
inline void lighting(const Surface& view,const Camera& cam,const Sun& sun,std::vector<Light>& out,
                     const std::vector<Stone>& stones={}) {
    const Track track(activeSection.longitude);
    const double up=track.at(cam.x).dot(sun.dir),along=track.tangentAt(cam.x).dot(sun.dir);
    const double scale=view.h/cam.span;
    const int reach=int(fmax(1.,round(.012*scale)));
    const int dir=along>0 ? -1 : 1;
    const double rise=fmax(0.,up)/fmax(.0001,fabs(along));
    const Sky moonsky(sun);
    const double incident=sqrt(sun.flux/590.);
    double horizon=1.e12;
    Relief relief(1./scale);
    out.resize(view.w);
    for(int k=0;k<view.w;++k) {
        const int x=dir>0 ? k : view.w-1-k;
        const double offset=(x+.5-view.w*.5)/scale;
        double a=asin(clamp(offset/radius,-1.,1.));
        if(cam.span<radius*.28)
            a=asin(clamp(offset/(radius+relief.height(cam.x+a*radius)),-1.,1.));
        const double altitude=up*cos(a)+along*sin(a);
        const double sky=smooth((altitude+.24)/.42);
        const double low=smooth((altitude+.17)/.19)*(1.-smooth(altitude/.24));
        const int l=x<reach ? 0 : x-reach,r=x+reach>=view.w ? view.w-1 : x+reach;
        const double slope=(view.edge[l].top-view.edge[r].top)/fmax(1.,r-l);
        const double incidence=(up-slope*along)/sqrt(1.+slope*slope);
        const double top=view.edge[x].top;
        const double visible=cam.span>1.e6 ? 1. : smooth((horizon-top+1.)/1.5);
        horizon=fmin(horizon,top)+rise;
        const double site=cam.x+a*radius;
        const auto pos=track.at(site);
        const double power=incident*sqrt(moonsky.transmission(pos));
        double ambient=.078+.26*sky;
        double lit=ambient+.76*power*visible*sqrt(fmax(0.,incidence))*smooth(altitude/.035);
        double soil=.085+.33*sky+.56*power*sqrt(fmax(0.,altitude));
        double air=.045+power*(.52*sky+.55*sqrt(fmax(0.,altitude)));
        const double toward=saturate(.45+along*(x/double(view.w)-.5)*1.1);
        const auto depth=fields.section(pos);
        // Trace a regional bedding surface through the section. Small
        // erosional relief cuts into it. Deeper packets bend towards the bed.
        double datum=0.,strain=0.;
        const double h=polarSample(fields.glacier,pos);
        if(h>0.) {
            const double regional=.5*(polarSample(fields.glacier,track.at(site-22000.))+
                                       polarSample(fields.glacier,track.at(site+22000.)));
            strain=clamp(.24*(regional-h)/fmax(h,100.),-.2,.2);
            const double u=radius*(pos.x*.83+pos.y*.54),v=radius*(pos.y*.96-pos.x*.28);
            const double fold=15.*sin(u/3400.+.8*sin(v/7600.))+4.*sin(v/780.+u/1400.)+
                              1.1*sin(u/207.+.65*sin(v/320.));
            strain+=.016*sin(u/1450.+v/3100.)+.005*sin(v/290.);
            const double erosion=relief.height(site)-measuredHeight(site);
            datum=fold-erosion*.76-(h-polarSample(atlas().polar,pos))-depth.water+h;
        }
        out[x]={float(lit),float(soil),float(air),float(low*toward*toward*(1.-smooth(cam.span/100000.))),
                float(scale*depth.water),float(scale*depth.dry),float(datum),
                float(1./scale),float(h),float(strain),float(lit),float(ambient)};
        if(!activeSection.caveCuts.empty() && cam.span<18000.) {
            const auto v=cavityAt(site);
            if(v.id>=0) out[x].cave=caveLight(v,top,scale,sun,power,sky);
        }
    }
    castStones(view,stones,out,along,up);
}
// Dust packets at several physical scales. Fade subpixel laminae instead
// of undersampling them. Identical integer sequence in the D3D shader.
inline float band(float z,float width,float footprint) {
    if(footprint>=width) return .5f;
    const float t=z/width;
    const int k=int(floorf(t));
    const float f=t-float(k);
    const float a=float(mixBits(uint32_t(k))&65535u)/65535.f;
    const float b=float(mixBits(uint32_t(k+1))&65535u)/65535.f;
    return .5f+(a+(b-a)*f*f*(3.f-2.f*f)-.5f)*fminf(1.f,2.f-2.f*footprint/width);
}
inline float dustAt(float z,float px) {
    const float packet=band(z+378.f,83.f,px);
    const float bed=band(z-113.f,17.f,px);
    const float fine=band(z+81.f,4.7f,px);
    const float dust=band(z+10.f,1.25f,px);
    const float lamina=band(z,.23f,px);
    const float crust=band(z+865.f,36.f,px);
    return .025f+.34f*packet*packet+.47f*bed*bed*bed*(.45f+crust)+.22f*crust*crust*crust+
           .37f*fine*fine*fine+.29f*dust*dust*dust+.15f*lamina*lamina;
}
// Nearby columns usually traverse the same strata. Cache the material
// coordinate at 1/16 px for this frame; each column still bends independently.
struct Laminae {
    struct Entry { int key=-2147483647; float value=0; };
    std::vector<Entry> cache;
    Pixel colour(const Light& s,float d) {
        if(s.basal<=0.f) return 0x9ca6a8;
        if(cache.empty()) cache.resize(32768);
        const float meters=d*s.interval;
        const float z=s.horizon+meters*(1.f+s.fraction);
        const int key=int(floorf(z*(16.f/s.interval)));
        auto& e=cache[uint32_t(key)&32767u];
        if(e.key!=key) {
            e.key=key;
            e.value=dustAt((float(key)+.5f)*(s.interval/16.f),s.interval);
        }
        const float base=fminf(1.f,fmaxf(0.f,1.f-(s.basal-meters)/55.f));
        return mix(0xc1ccce,0x684431,saturate(e.value+.32f*base*base));
    }
};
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
inline void illuminate(Surface& view,const Camera& camera,const Sun& sun,std::vector<Light>& light,
                       const std::vector<Stone>& stones={}) {
    lighting(view,camera,sun,light,stones);
    Laminae strata;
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
                const auto water=strata.colour(s,float(d+.5)-s.dry);
                p=amount==1. && !dry ? water : mix(p,mix(water,0xe2ddd1,dry/fmax(.001,amount)),amount);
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
    if(!activeSection.caveCuts.empty()) for(int x=0;x<view.w;++x) {
        const auto& cut=light[x].cave;
        const int lo=int(fmax(0.,ceil(cut.roof-.5)));
        const int hi=int(fmin(view.h,ceil(cut.bed-.5)));
        for(int y=lo;y<hi;++y) view.pixels[size_t(y)*view.w+x]=cut.colour(y+.5f);
    }
}
} // namespace mars
