#pragma once
#include "../sim/core/astro.hpp"

namespace mars {
struct Orbit {
    bool enabled=false;
    double longitude=276.*deg, latitude=12.*deg, zoom=1.;
    int target=0; // 0 Mars, 1 Phobos, 2 Deimos
    static constexpr double minZoom=.105,overview=.13,maxZoom=8.;
    void magnify(double factor) { zoom=clamp(zoom*factor,target?.25:minZoom,target?2.5:maxZoom); }
    double facing(double seconds) const { return positive(longitude-spin(seconds)); }
    void center(Vec point,double seconds) {
        longitude=positive(point.longitude()+spin(seconds));
        latitude=point.latitude();
    }
};
struct GlobeView {
    Vec front,right,up;
    double cx,cy,r;
    GlobeView(const Orbit& orbit,double seconds,int w,int h) {
        const double lon=orbit.facing(seconds),lat=orbit.latitude;
        front=radial(lon,lat);
        right={-sin(lon),cos(lon),0.};
        up={-sin(lat)*cos(lon),-sin(lat)*sin(lon),cos(lat)};
        cx=w*.5; cy=h*.5; r=.432*fmin(w,h)*orbit.zoom;
    }
    bool pick(double px,double py,Vec& p) const {
        const double u=(px-cx)/r,v=(cy-py)/r,zz=1.-u*u-v*v;
        if(zz<0) return false;
        p=front*sqrt(zz)+right*u+up*v;
        return true;
    }
};
} // namespace mars
