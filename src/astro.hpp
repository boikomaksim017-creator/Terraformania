#pragma once
#include <math.h>

namespace mars {
constexpr double tau=6.283185307179586, deg=tau/360.;
constexpr double radius=3396000., length=tau*radius;
constexpr double solSeconds=88775.244, sidereal=88642.663, year=668.5921*solSeconds;
constexpr double obliquity=25.19*deg, perihelion=251.*deg, eccentricity=.0934;
constexpr double originLon=226.921875*deg;

inline double clamp(double x,double a,double b) { return x<a ? a : (x>b ? b : x); }
inline double saturate(double x) { return clamp(x,0,1); }
inline double smooth(double x) { x=saturate(x); return x*x*(3-2*x); }
inline double positive(double a) { double t=fmod(a,tau); return t<0 ? t+tau : t; }
struct Vec {
    double x,y,z;
    Vec operator+(Vec b) const { return {x+b.x,y+b.y,z+b.z}; }
    Vec operator*(double k) const { return {x*k,y*k,z*k}; }
    double dot(Vec b) const { return x*b.x+y*b.y+z*b.z; }
    double longitude() const { return positive(atan2(y,x)); }
    double latitude() const { return asin(clamp(z,-1.,1.)); }
};
inline Vec radial(double lon,double lat) { return {cos(lat)*cos(lon),cos(lat)*sin(lon),sin(lat)}; }

// A plane through the centre. Negative longitude selects the original high
// resolution transect. Other sections run north along the chosen meridian.
struct Track {
    Vec a,b;
    explicit Track(double meridian=-1.) {
        if(meridian>=0) {
            a=radial(meridian,0.);
            b={0,0,1};
        } else {
            a=radial(originLon,17.328125*deg);
            const Vec end=radial(294.796875*deg,-12.203125*deg);
            const double dot=a.dot(end);
            b=(end+a*(-dot))*(1./sqrt(1.-dot*dot));
        }
    }
    Vec at(double x) const { return a*cos(x/radius)+b*sin(x/radius); }
    Vec tangentAt(double x) const { return b*cos(x/radius)+a*(-sin(x/radius)); }
};

// Idealised Kepler ellipse with a fixed axis. The simulation starts at Ls=0,
// at local noon on the first survey longitude. No Earth calendar or ephemeris.
inline double meanAnomaly(double ls) {
    double f=ls-perihelion;
    double e=atan2(sqrt(1.-eccentricity*eccentricity)*sin(f),eccentricity+cos(f));
    return e-eccentricity*sin(e);
}
inline double seasonTime(double ls) {
    return positive(meanAnomaly(ls)-meanAnomaly(0.))*year/tau;
}
inline double spin(double seconds) { return fmod(seconds,sidereal)*tau/sidereal; }
struct Sun {
    Vec dir;
    double ls,flux,declination,time;
    explicit Sun(double seconds=0):time(seconds) {
        const double m=meanAnomaly(0.)+tau*fmod(seconds,year)/year;
        double e=m;
        for(int i=0;i<5;++i) e-=(e-eccentricity*sin(e)-m)/(1.-eccentricity*cos(e));
        const double f=atan2(sqrt(1.-eccentricity*eccentricity)*sin(e),cos(e)-eccentricity);
        ls=positive(perihelion+f);
        if(tau-ls<1.e-12) ls=0.;
        const double dist=1.-eccentricity*cos(e);
        flux=590./(dist*dist);
        declination=asin(sin(obliquity)*sin(ls));
        const double ra=atan2(cos(obliquity)*sin(ls),cos(ls));
        dir=radial(originLon+ra-spin(seconds),declination);
    }
    double hour(double lon) const { return positive(lon-dir.longitude()+tau*.5)*24./tau; }
    int season(double latitude) const { return (int(ls/(tau*.25))+(latitude<0?2:0))%4; }
};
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
