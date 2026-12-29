#pragma once
#include "atlas.hpp"
#include "air.hpp"

namespace mars {
constexpr int gridW=120,gridH=60,cellCount=gridW*gridH;
constexpr double planetArea=2.*tau*radius*radius;
struct Site {
    Vec normal;
    double area,elevation,weight;
};

inline int cellIndex(double longitude,double latitude) {
    int x=int(positive(longitude)*gridW/tau)%gridW;
    int y=int(clamp((.25-latitude/tau)*gridW,0.,gridH-1.));
    return y*gridW+x;
}

inline const std::vector<Site>& grid() {
    static const std::vector<Site> sites=[] {
        std::vector<Site> result(cellCount);
        const double da=tau/gridW;
        double total=0;
        for(int i=0;i<cellCount;++i) {
            double lon=da*(i%gridW+.5),lat=tau*.25-da*(i/gridW+.5);
            double z=0;
            if(!atlas.samples.empty()) {
                for(int u=-1;u<=1;++u) for(int v=-1;v<=1;++v)
                    z+=atlas.elevation(lon+u*da/3.,lat+v*da/3.)/9.;
            }
            double a=radius*radius*da*(sin(lat+.5*da)-sin(lat-.5*da));
            double weight=exp(-z/10700.);
            result[i]={radial(lon,lat),a,z,weight};
            total+=weight*a;
        }
        for(auto& site:result) site.weight*=planetArea/total;
        return result;
    }();
    return sites;
}

} // namespace mars
