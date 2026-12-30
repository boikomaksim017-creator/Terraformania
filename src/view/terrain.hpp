#pragma once
#include "../sim/caves/caverns.hpp"
#include "projection.hpp"
#include "../sim/planet/atlas.hpp"
#include <vector>
#include <stdint.h>
#include <stdlib.h>
#include <string.h>

namespace mars {
using Pixel = uint32_t;
inline constexpr short heights[] = {
#include "../profile.inc"
};
constexpr int count = sizeof(heights) / sizeof(heights[0]);
static_assert(count == 11520);
constexpr double step = length / count;
constexpr double start = 2344.0 * step;

inline double wrap(double x) { return x - length * floor(x / length); }
inline double tangent(double a, double b) { return a*b <= 0 ? 0 : 2*a*b/(a+b); }
inline uint32_t mixBits(uint32_t v) {
    v=(v^(v>>16))*0x7feb352du;
    v=(v^(v>>15))*0x846ca68bu;
    return v^(v>>16);
}

struct CaveCut { int id; double x,offset,north,east; };
// Only the small set of new craters intersecting the current great
// circle participates in terrain queries. Keep the MOLA datum untouched.
struct Crater {
    double x,offset,diameter;
    uint64_t impactTick=0;
    double elevation(double along) const {
        double dx=along-x;
        dx-=length*round(dx/length);
        if(fabs(dx)>diameter) return 0.;
        const double u=2.*sqrt(dx*dx+offset*offset)/diameter;
        const double bowl=1.-saturate(u*u);
        return diameter*(.033*smooth(1.-fabs(u-1.)/.36)-.145*bowl*bowl);
    }
};
// Single-window view cache. The simulation never reads these values.
struct SectionState {
    const short* profile=heights;
    short section[count]{};
    double sheetLift[count]{};
    unsigned revision=0;
    double longitude=-1.;
    std::vector<CaveCut> caveCuts;
    std::vector<Crater> craters;
    uint64_t first=0,end=0;
    double lastMeridian=-1.;
};
inline SectionState activeSection;
inline void selectCaves(double lon) {
    activeSection.caveCuts.clear();
    const Track track(lon);
    const Vec normal=cross(track.a,track.b);
    for(int id=0;id<caveCount;++id) {
        const auto& c=caverns()[id];
        const double off=radius*c.site.dot(normal);
        if(fabs(off)>=c.major) continue;
        const double x=positive(atan2(c.site.dot(track.b),c.site.dot(track.a)))*radius;
        const auto t=track.tangentAt(x);
        activeSection.caveCuts.push_back({id,x,off,t.dot(c.north),t.dot(c.east)});
    }
}
inline VoidSpan cavityAt(double x) {
    for(const auto& cut:activeSection.caveCuts) {
        const auto& c=caverns()[cut.id];
        const double dx=remainder(x-cut.x,length);
        if(fabs(dx)>c.major) continue;
        // The track normal points west for a northbound cut.
        const auto v=c.section(cut.id,dx*cut.north-cut.offset*cut.east,
                                      dx*cut.east+cut.offset*cut.north);
        if(v.id>=0) return v;
    }
    return {};
}

inline void selectSection(double longitude) {
    if(activeSection.longitude==longitude) return;
    activeSection.longitude=longitude;
    selectCaves(longitude);
    ++activeSection.revision;
    if(longitude<0) { activeSection.profile=heights; return; }
    const Track track(longitude);
    for(int i=0;i<count;++i) {
        const Vec p=track.at(i*step);
        activeSection.section[i]=short(round(atlas().elevation(p.longitude(),p.latitude())));
    }
    activeSection.profile=activeSection.section;
}

// Monotone cubic interpolation, including the seam at longitude parameter zero.
inline double measuredHeight(double x) {
    double t = wrap(x) / step;
    int i = int(t);
    double f = t - i;
    if (i == count) i = 0;
    auto point=[](int j) { return activeSection.profile[j]+activeSection.sheetLift[j]; };
    double a=point(i ? i-1 : count-1), b=point(i);
    double c=point((i+1)%count), d=point((i+2)%count);
    double m = tangent(b-a,c-b), n = tangent(c-b,d-c);
    return b + f * (m + f * (3*(c-b)-2*m-n + f*(m+n-2*(c-b))));
}

inline void selectImpacts(const SpaceHistory& history) {
    auto& first=activeSection.first;
    auto& end=activeSection.end;
    auto& meridian=activeSection.lastMeridian;
    if(meridian==activeSection.longitude && first==history.start && end==history.impacts) return;
    const bool reset=meridian!=activeSection.longitude || first!=history.start || end>history.impacts;
    bool changed=reset && !activeSection.craters.empty();
    if(reset) activeSection.craters.clear();
    const Track track(activeSection.longitude);
    const Vec normal=cross(track.a,track.b);
    for(uint64_t j=reset?history.start:end;j<history.impacts;++j) {
        const Impact impact(j);
        const double offset=impact.site.dot(normal)*radius;
        if(fabs(offset)>impact.diameter*1.6) continue;
        const double angle=atan2(impact.site.dot(track.b),impact.site.dot(track.a));
        activeSection.craters.push_back({wrap(angle*radius),offset,impact.diameter,impact.tick});
        changed=true;
    }
    meridian=activeSection.longitude; first=history.start; end=history.impacts;
    if(changed) ++activeSection.revision;
}

// Rounded forms below the MOLA sampling interval. A cubic B-spline keeps
// the slope and curvature continuous even where the control points change.
struct Relief {
    struct Band {
        int cells;
        double metres;
        uint32_t seed;
    };
    static constexpr Band bands[] = {
        {  26911, 86.0, 1307 },
        {  87301, 20.0, 3259 },
        { 268979,  5.2, 5323 },
        { 822593,  1.4, 7507 },
        {1982303,  0.3, 9901 },
        // Metre-scale undulations down to fine changes in the soil surface.
        // Each layer has an integer number of cells around the planet.
        {   5242861, .3800, 11503 },
        {  13883003, .1630, 13411 },
        {  36871229, .0700, 16217 },
        {  94604291, .0280, 19751 },
        { 257180501, .0105, 21277 },
        { 648132791, .0043, 25409 },
        {1720860023, .0016, 30139 },
    };
    static constexpr int bandCount = sizeof bands / sizeof *bands;
    double amplitude[bandCount]{};
    int active=0;

    explicit Relief(double metresPerPixel=0) {
        for (const Band& b:bands) {
            double cell=length/b.cells;
            // Fade only when the feature becomes subpixel. Never reseed on zoom.
            double keep=1.-smooth((metresPerPixel/cell-.22)/.42);
            if(keep<=0) break;
            amplitude[active++]=b.metres*keep;
        }
    }

    static double control(int i,const Band& b) {
        if(i<0) i+=b.cells;
        if(i>=b.cells) i-=b.cells;
        return double(mixBits(uint32_t(i)+b.seed))*(2.0/4294967295.0)-1.;
    }
    double field(double turns) const {
        double sum=0;
        for(int k=0;k<active;++k) {
            const Band& b=bands[k];
            double u=turns*b.cells;
            int i=int(u);
            double t=u-i, s=1.-t;
            sum+=amplitude[k]*(s*s*s*control(i-1,b)
                  +(4.-6.*t*t+3.*t*t*t)*control(i,b)
                  +(4.-6.*s*s+3.*s*s*s)*control(i+1,b)
                  +t*t*t*control(i+2,b));
        }
        return sum/6.;
    }

    // Consecutive screen columns tend to share the same two anchor points.
    int segment=-1;
    double left=0, right=0;
    double height(double x) {
        double base=measuredHeight(x);
        for(const auto& pit:activeSection.craters) base+=pit.elevation(x);
        if(!active) return base;
        double t=wrap(x)/step;
        int i=int(t);
        if(i!=segment) {
            segment=i;
            left=field(double(i)/count);
            right=field(double(i+1)/count);
        }
        // Remove the displacement at both measured endpoints, without
        // imposing a flat tangent on the small hills at those locations.
        return base+field(t/count)-(left+(right-left)*smooth(t-i));
    }
};

struct Camera {
    static constexpr double minSpan=1.0;
    static constexpr double wheelStep=1.2;
    double x = start;                  // distance along the great circle, metres
    double span = 18000.0;             // vertical size of the viewport, metres
    double shift = 0;                  // user pan as fraction of viewport height

    // Centre a close-up on the cave floor. At survey scale the surface
    // remains the datum, so the complete entrance and vault fit in view.
    double focusDepth() const {
        if(activeSection.caveCuts.empty()) return 0.;
        const auto cut=cavityAt(x);
        if(cut.id<0) return 0.;
        const double d=caverns()[cut.id].depth;
        return cut.floor*smooth((1.85*d-span)/(1.35*d));
    }
    double maxSpan(int w, int h) const {
        return 2.45*radius * (w<h ? double(h)/w : 1.0);
    }
    double boundedSpan(double requested, int w, int h) const {
        return clamp(requested,minSpan,maxSpan(w,h));
    }
    double wheelTarget(double current, double notches, int w, int h) const {
        return boundedSpan(current*pow(wheelStep,-notches),w,h);
    }
    // At close range convert screen metres to distance along the reference
    // sphere, accounting for the elevation of the visible terrain.
    double localFactor() const {
        if(span>=18000) return 1.;
        const double elevation=Relief().height(x);
        return 1.-(1.-smooth(span/18000.))*elevation/(radius+elevation);
    }
    void pan(double dx, double dy, int h) {
        x = wrap(x - dx * span / h * localFactor());
        shift = clamp(shift + dy/h, -.51, .40);
    }
    void zoom(double factor, double focus, int w, int h) {
        const double next = boundedSpan(span*factor,w,h);
        // Track the point under the cursor locally. At orbital scales the
        // horizontal axis becomes angular, so fade to centre-based zoom.
        x = wrap(x + focus*(span-next)*localFactor()*(1-smooth((span/radius-.25)/.8)));
        span = next;
    }
};

inline Pixel blend(Pixel a, Pixel b, unsigned k) {
    unsigned rb = (a & 0xff00ffu)*(256-k)+(b & 0xff00ffu)*k;
    unsigned g  = (a & 0x00ff00u)*(256-k)+(b & 0x00ff00u)*k;
    return ((rb>>8)&0xff00ffu) | ((g>>8)&0xff00u);
}
inline Pixel mix(Pixel a, Pixel b, double x) { return blend(a,b,unsigned(256*saturate(x)+.5)); }

struct Edge { double top, bottom; };
struct Surface {
    int w = 0, h = 0;
    Pixel* pixels = nullptr;
    Edge* edge = nullptr;
    ~Surface() { free(pixels); free(edge); }
    Surface() = default;
    Surface(const Surface&) = delete;
    Surface& operator=(const Surface&) = delete;
    bool resize(int width, int rows, bool pixelsNeeded=true) {
        if(width == w && rows == h && edge && (!pixelsNeeded || pixels)) return true;
        if(width < 1 || rows < 1 || double(width)*rows > 64000000) return false;
        Pixel *p = pixelsNeeded ? static_cast<Pixel*>(malloc(sizeof(Pixel)*width*rows)) : nullptr;
        Edge *e = static_cast<Edge*>(malloc(sizeof(Edge)*width));
        if((pixelsNeeded && !p) || !e) { free(p); free(e); return false; }
        free(pixels); free(edge);
        pixels=p; edge=e; w=width; h=rows;
        return true;
    }

    // Orthographic projection of a thin section through the planet.
    // The local horizon can be kilometres from the reference sphere.
    // Work in double precision before rasterising in window coordinates.
    void silhouette(const Camera& cam, double scale, double cy, Relief& relief) {
        auto height=[&](double x){return relief.height(x);};
        const double r = scale*radius;
        const double half = w*.5;
        if (r > half*1.65 && cy > h+2) {
            // At street and regional scales, each visible column intersects
            // only the near arc. Invert x = (radius + height) * sin(angle).
            for(int i=0;i<w;++i) {
                double offset=(i+.5-half)/scale;
                double u = offset/(radius+height(cam.x+offset));
                double a = asin(u);
                double outer = radius+height(cam.x+a*radius);
                a = asin(offset/outer);
                outer=radius+height(cam.x+a*radius);
                edge[i] = {cy-scale*sqrt(outer*outer-offset*offset),h+1.0};
            }
            return;
        }
        // At the limb several segments can overlap. Accumulate the extreme
        // intersections, retaining the actual elevations even at full zoom out.
        for(int i=0;i<w;++i) edge[i]={h+1.,-1.};
        double x0=half, y0=cy+(radius+height(cam.x-length*.5))*scale;
        int n=int(tau*r*1.1);
        if(n<count) n=count;
        for(int j=1;j<=n;++j) {
            double a=tau*(double(j)/n-.5);
            double rho=(radius+height(cam.x+a*radius))*scale;
            double x1=half+rho*sin(a), y1=cy-rho*cos(a);
            double l=x0<x1?x0:x1, q=x0<x1?x1:x0;
            int lo=int(ceil(l-.5)), hi=int(ceil(q-.5));
            if(lo<0)lo=0;
            if(hi>w)hi=w;
            for(int i=lo;i<hi;++i){
                const double y=y0+(y1-y0)*((i+.5-x0)/(x1-x0));
                if(y<edge[i].top) edge[i].top=y;
                if(y>edge[i].bottom) edge[i].bottom=y;
            }
            x0=x1; y0=y1;
        }
    }

    // Two restrained gradients and sub-pixel coverage along the terrain.
    // The sky fades into space as the field of view grows.
    static constexpr Pixel space=0x080809;
    static constexpr Pixel soil=0x80452f;
    static Pixel sky(double elevation,double span) {
        const double altitudeBlend=smooth((span-18000.)/160000.);
        double z=elevation/39000.;
        double dusk=saturate(elevation/(span*.86));
        Pixel low=mix(0xb37357,0x885845,dusk);
        Pixel high=mix(0xab694b,0x3e241e,smooth(z*.53));
        high=mix(high,space,smooth((z-.4)/1.9));
        return mix(low,high,altitudeBlend);
    }

    struct Projection { double scale, orbital, ground, cy; };
    Projection project(const Camera& cam) {
        double scale=h/cam.span;
        double orbital = smooth((cam.span/radius-.28)/1.95);
        Relief relief(1./scale);
        double ground=relief.height(cam.x)-cam.focusDepth();
        double cy=h*(.583+cam.shift)+(radius+ground)*scale;
        cy += (h*.5-cy)*orbital;
        silhouette(cam,scale,cy,relief);

        return {scale,orbital,ground,cy};
    }

    void draw(const Camera& cam) {
        if(!pixels) return;
        const auto [scale,orbital,ground,cy]=project(cam);
        // Only the curved transition to space needs a radial lookup table.
        // On the surface the gradient is constant along each scanline.
        const bool local=cam.span<=18000;
        constexpr int lutSize=4096;
        Pixel table[lutSize];
        double lo = (radius+ground*(1.-smooth(cam.span/500000.)))*scale;
        double maxAlt=90500.+230000.*(1.-smooth((cam.span-178000.)/50000.));
        double hi=lo+maxAlt*scale;
        double mul=(lutSize-1)/(hi*hi-lo*lo);
        if(!local) for(int j=0;j<lutSize;++j)
            table[j]=sky((sqrt(lo*lo+j/mul)-lo)/scale,cam.span);

        double ymin=h, ymax=0;
        for(int i=0;i<w;++i){
            if(edge[i].top<ymin) ymin=edge[i].top;
            if(edge[i].top>ymax) ymax=edge[i].top;
        }
        const double base=cy-(radius+ground)*scale;
        for(int y=0;y<h;++y) {
            Pixel* row=pixels+size_t(w)*y;
            Pixel air=sky((base-y-.5)/scale,cam.span);
            Pixel dirt=mix(soil,0x8a4c34, (y-base)/h*.9*(1-orbital));
            if(local && (y+1<=ymin || y>=ymax)) {
                Pixel fill=(y+1<=ymin)?air:dirt;
                for(int i=0;i<w;++i) row[i]=fill;
                continue;
            }
            const double dy=y+.5-cy, b=(dy*dy-lo*lo)*mul;
            for(int i=0;i<w;++i) {
                const Edge e=edge[i];
                if(y>=e.top && y+1<=e.bottom) { row[i]=dirt; continue; }
                Pixel skyColour=air;
                if(!local) {
                    const double x=i+.5-w*.5;
                    const double f=x*x*mul+b;
                    skyColour=f>=lutSize?space:table[f>0?int(f):0];
                }
                if(y+1<=e.top || y>=e.bottom) row[i]=skyColour;
                else {
                    double coverage = 1.-saturate(e.top-y)-saturate(y+1-e.bottom);
                    row[i]=mix(skyColour,dirt,coverage);
                }
            }
        }
    }
};
} // namespace mars
