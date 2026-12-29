#pragma once
#include "astro.hpp"
#include <cstdint>

namespace mars {
inline Vec unit(Vec v) { return v*(1./sqrt(v.dot(v))); }
inline Vec cross(Vec a,Vec b) {
    return {a.y*b.z-a.z*b.y,a.z*b.x-a.x*b.z,a.x*b.y-a.y*b.x};
}

// JPL SSD, MAR099 mean elements and volume-equivalent radii (m, s, rad).
// ESA Mars Express approximate semi-axes. Fixed planes referenced to the
// equator instead of the local Laplace planes. Epoch angles are game choices.
struct Moon {
    const wchar_t* name;
    double a,e,period,tilt,node,phase,meanRadius;
    Vec axes;
    Vec point(double anomaly,double time) const {
        const double x=a*(cos(anomaly)-e),y=a*sqrt(1.-e*e)*sin(anomaly);
        const double lon=node-spin(time);
        return {x*cos(lon)-y*cos(tilt)*sin(lon),x*sin(lon)+y*cos(tilt)*cos(lon),y*sin(tilt)};
    }
    Vec at(double time) const {
        const double m=phase+tau*fmod(time,period)/period;
        double u=m;
        for(int i=0;i<3;++i) u-=(u-e*sin(u)-m)/(1.-e*cos(u));
        return point(u,time);
    }
};
inline constexpr Moon moons[]={
    {L"Фобос",9375000.,.015,.3187*86400.,1.1*deg,originLon,-54*deg,11080.,{13400.,11200.,9200.}},
    {L"Деймос",23457000.,0.,1.2625*86400.,1.8*deg,originLon+65*deg,44*deg,6200.,{7500.,6100.,5200.}}
};

// Area of the intersection of two apparent discs / area of the solar disc.
// All three distances in a common plane perpendicular to the solar ray.
inline double overlap(double sun,double body,double d) {
    if(d>=sun+body) return 0.;
    if(d<=fabs(sun-body)) return fmin(1.,body*body/(sun*sun));
    const double x=(d*d+sun*sun-body*body)/(2.*d);
    const double y=d-x;
    const double h=sqrt(fmax(0.,sun*sun-x*x));
    return saturate((sun*sun*atan2(h,x)+body*body*atan2(h,y)-d*h)/(.5*tau*sun*sun));
}
inline double blocked(Vec toBody,double bodyRadius,Vec dir,double slope) {
    const double z=toBody.dot(dir);
    if(z<=0.) return 0.;
    const double r=z*slope;
    const Vec offset=toBody+dir*(-z);
    const double d2=offset.dot(offset);
    return d2>=(r+bodyRadius)*(r+bodyRadius) ? 0. : overlap(r,bodyRadius,sqrt(d2));
}
struct Sky {
    Vec dir,centre[2];
    double slope;
    explicit Sky(const Sun& sun):dir(sun.dir),centre{moons[0].at(sun.time),moons[1].at(sun.time)},
        // Nominal solar radius (IAU 2015), Mars semi-major axis (ESA), metres.
        slope(695700000./227940000000.*sqrt(sun.flux/590.)) {}
    double transmission(Vec normal) const {
        if(normal.dot(dir)<=0.) return 1.;
        double k=1.;
        for(int i=0;i<2;++i)
            k*=1.-blocked(centre[i]+normal*(-radius),moons[i].meanRadius,dir,slope);
        return k;
    }
    double light(int i) const { return 1.-blocked(centre[i]*(-1.),radius,dir,slope); }
    // Sunward intersection of the shadow axis with the reference sphere.
    bool footprint(int i,Vec& p) const {
        const double z=centre[i].dot(dir);
        const Vec offset=centre[i]+dir*(-z);
        const double h=radius*radius-offset.dot(offset);
        if(z<=0 || h<0) return false;
        p=(offset+dir*sqrt(h))*(1./radius);
        return true;
    }
};

// First subsequent conjunction with the shadow axis on Mars. Bracket
// successive orbits, then refine only at the model's six-second resolution.
inline uint64_t nextTransit(uint64_t ticks,int i) {
    auto east=[&](uint64_t t) {
        const double time=6.*t;
        return cross(Sun(time).dir,moons[i].at(time)).z;
    };
    const uint64_t stride=uint64_t(moons[i].period/48.);
    const uint64_t stop=ticks+uint64_t(year/6.);
    uint64_t a=ticks+1;
    double last=east(a);
    for(uint64_t b=a+stride;b<stop;b+=stride) {
        const double now=east(b);
        if(last<0 && now>=0) {
            uint64_t lo=a,hi=b;
            while(hi-lo>1) {
                const auto mid=(lo+hi)/2;
                if(east(mid)<0) lo=mid; else hi=mid;
            }
            Vec p{};
            // A slightly oblique view separates the moon itself from its
            // shadow on the orthographic globe, keeping the site clickable.
            if(Sky(Sun(6.*hi)).footprint(i,p)) {
                if(Sky(Sun(6.*(hi+20))).footprint(i,p)) return hi+20;
                return hi;
            }
        }
        a=b; last=now;
    }
    return ticks;
}

// MAVEN (NASA, 2015): order of 100 g/s at contemporary Mars. Solar
// distance and illustrative 2-sol disturbances, not observed space weather.
inline double windFactor(const Sun& sun) {
    const double x=fmod(sun.time/solSeconds,27.)-5.;
    return sun.flux/590.*(1.+4.*smooth(1.-fabs(x)));
}
inline double escapeRate(const Sun& sun) { return .1*windFactor(sun); } // kg/s

// MRO (JPL, 2013): ~200 new sites >=3.9 m per Earth year. One impact
// per time bin with deterministic jitter. Positions uniform in solid angle.
struct Impact {
    static constexpr uint64_t interval=26298; // 365.25 d / 200 / 6 s
    uint64_t tick;
    Vec site;
    double diameter;
    static double draw(uint64_t id,unsigned salt) {
        uint32_t v=uint32_t(id)*0x9e3779b9u+salt;
        v=(v^(v>>16))*0x7feb352du;
        v=(v^(v>>15))*0x846ca68bu;
        return double(v^(v>>16))/4294967296.;
    }
    static uint64_t when(uint64_t id) {
        return id*interval+1+uint64_t(draw(id,41)*(interval-1));
    }
    static uint64_t countAt(uint64_t ticks) {
        const auto id=ticks/interval;
        return id+(ticks>=when(id));
    }
    explicit Impact(uint64_t id):tick(when(id)),
        site(radial(tau*draw(id,11),asin(2.*draw(id,221)-1.))),
        diameter(3.9/sqrt(.01+.99*draw(id,18))) {}
};

struct SpaceHistory {
    double escaped=0.; // kg of oxygen-equivalent mass actually removed
    uint64_t start=0,impacts=0; // global event indices, start inclusive
};
} // namespace mars
