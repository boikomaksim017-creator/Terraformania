#pragma once
#include "atlas.hpp"

namespace mars {
enum class RockType { basalt, layered, breccia, rounded };

// These are probabilities of fracture habits, not a mineralogical map.
// Coherent source patches are sampled at a fixed distance on the planet.
struct Outcrop {
    double exposure,volcanic,sedimentary,broken;
    static Outcrop at(Vec p) {
        const double lon=p.longitude(),lat=p.latitude();
        auto province=[&](double east,double north,double w,double h) {
            double u=remainder(lon/deg-east,360.)/w,v=(lat/deg-north)/h;
            return smooth(1.-u*u-v*v);
        };
        const double lava=fmax(province(244.,9.,38.,49.),province(147.,19.,25.,28.));
        const double beds=fmax(province(283.,-10.,30.,10.),
            fmax(province(137.4,-5.4,1.9,1.9),province(77.6,18.4,.65,.65)));
        const double ti=atlas.inertia.empty()?0.:atlas.thermalInertia(lon,lat);
        const double compact=ti>0. ? smooth((ti-75.)/340.) : .4;
        double relief=.2,basin=0.;
        if(!atlas.samples.empty()) {
            const auto m=atlas.sample(p);
            relief=saturate(hypot(m.east,m.north)*2.5);
            basin=smooth((-m.elevation-1.)/4.);
        }
        return {.23+.52*compact+.22*relief,lava, fmax(beds,.42*basin*(1.-lava)),relief};
    }
    void ejecta(double x) {
        for(const auto& pit:craters) {
            double d=hypot(remainder(x-pit.x,length),pit.offset)/pit.diameter;
            if(d>=1.6) continue;
            const double debris=smooth((d-.18)/.3)*smooth((1.6-d)/1.1);
            exposure=exposure*smooth(d/.34)+debris;
            broken=fmax(broken,debris*2.);
        }
    }
    RockType type(double sample) const {
        const double basalt=.39+.87*volcanic;
        const double layered=.17+1.4*sedimentary;
        const double breccia=.12+.48*broken*broken;
        sample*=basalt+layered+breccia+.25*(1.-.65*volcanic);
        if(sample<breccia) return RockType::breccia;
        if(sample<breccia+layered) return RockType::layered;
        return sample<breccia+layered+basalt ? RockType::basalt : RockType::rounded;
    }
};

// Reuse regional properties for all gravel in one fixed 116 m interval.
// Two smaller scales represent scattered blocks and clusters of splinters.
struct Geology {
    Track track{surveyLon};
    uint32_t seed=surveyLon<0 ? 737u : mixBits(uint32_t(round(positive(surveyLon)*radius*10.)));
    int segment=-1;
    Outcrop source{};
    double patches(double x,int n,uint32_t salt) const {
        const double u=wrap(x)*n/length;
        const int i=int(u);
        auto knot=[&](int j){return mixBits(seed^salt^uint32_t(j%n))*(1./4294967296.);};
        const double f=smooth(u-i);
        return (1.-f)*knot(i)+f*knot(i+1);
    }
    Outcrop sample(double x,bool floor) {
        constexpr double interval=step/16.;
        const int index=int(wrap(x)/interval);
        if(segment!=index) {
            segment=index;
            source=Outcrop::at(track.at((index+.5)*interval));
        }
        Outcrop local=source;
        local.exposure*=.38+.96*patches(x,count*150,9349)+.72*patches(x,count*4550,5231);
        local.ejecta(x);
        if(floor) { local.volcanic=1.; local.broken=1.5; local.exposure+=.54; }
        return local;
    }
};
} // namespace mars
