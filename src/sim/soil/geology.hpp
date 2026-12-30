#pragma once
#include "../planet/atlas.hpp"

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
        const double ti=atlas().inertia.empty()?0.:atlas().thermalInertia(lon,lat);
        const double compact=ti>0. ? smooth((ti-75.)/340.) : .4;
        double relief=.2,basin=0.;
        if(!atlas().samples.empty()) {
            const auto m=atlas().sample(p);
            relief=saturate(hypot(m.east,m.north)*2.5);
            basin=smooth((-m.elevation-1.)/4.);
        }
        return {.23+.52*compact+.22*relief,lava, fmax(beds,.42*basin*(1.-lava)),relief};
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

} // namespace mars
