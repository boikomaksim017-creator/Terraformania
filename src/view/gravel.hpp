#pragma once
#include "../sim/soil/geology.hpp"
#include "terrain.hpp"

namespace mars {
// Reuse regional properties for all gravel in one fixed 116 m interval.
// Two smaller scales represent scattered blocks and clusters of splinters.
struct Geology {
    static void ejecta(Outcrop& rock,double x) {
        for(const auto& pit:activeSection.craters) {
            double d=hypot(remainder(x-pit.x,length),pit.offset)/pit.diameter;
            if(d>=1.6) continue;
            const double debris=smooth((d-.18)/.3)*smooth((1.6-d)/1.1);
            rock.exposure=rock.exposure*smooth(d/.34)+debris;
            rock.broken=fmax(rock.broken,debris*2.);
        }
    }
    Track track{activeSection.longitude};
    uint32_t seed=activeSection.longitude<0 ? 737u : mixBits(uint32_t(round(positive(activeSection.longitude)*radius*10.)));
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
        ejecta(local,x);
        if(floor) { local.volcanic=1.; local.broken=1.5; local.exposure+=.54; }
        return local;
    }
};
} // namespace mars
