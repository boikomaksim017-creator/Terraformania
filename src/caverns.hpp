#pragma once
#include "space.hpp"
#include <vector>

namespace mars {
// Depths in metres below the local surface. A zero roof is an open shaft.
struct VoidSpan {
    int id=-1;
    double roof=0.,floor=0.,north=0.,east=0.;
    bool open() const { return id>=0 && roof==0.; }
    bool contains(double depth) const { return id>=0 && depth>=roof && depth<floor; }
};

constexpr int caveCount=1200;
struct Cavern {
    Vec site,north,east;
    double mouth,depth,major,minor,azimuth,phase; // radii and depth in m, angles in rad
    double axisDepth() const { return .66*depth; }
    double aperture() const { return .5*tau*mouth*mouth; }
    double walls() const { return tau*major*minor+tau*mouth*depth; }
    double span() const {
        const double halfWidth=1./hypot(cos(azimuth)/major,sin(azimuth)/minor);
        return fmax(2.25*depth,1.39*halfWidth);
    }

    VoidSpan section(int id,double n,double e) const {
        const double a=(n*cos(azimuth)+e*sin(azimuth))/major;
        const double b=(e*cos(azimuth)-n*sin(azimuth))/minor;
        const double r=sqrt(n*n+e*e)/mouth;
        const double u=a*a+b*b;
        if(u>=1.) return {};
        // An arched passage under a fractured roof, a central pile of talus
        // and a short bevel where the skylight breaks through the vault.
        const double arch=sqrt(1.-u);
        const double waviness=.055*sin(13.*a+9.*b+phase)+.03*sin(31.*a-16.*b)
                              +.018*sin(75.*a+23.*b)+.009*sin(157.*a-91.*b);
        const double roof=depth*(.66-arch*(.39+waviness))*smooth((r-1.)/(.16+.065*sin(phase)));
        const double floor=depth*(.66+arch*(.37-.52*waviness-.15*smooth(1.-r)));
        return {id,roof,floor,n,e};
    }
};

// Synthetic skylights, not identifications. Regional distribution and
// dimensional assumptions are documented in data/GEOLOGY.md.
inline const std::vector<Cavern>& caverns() {
    static const auto sites=[] {
        struct Province { double lon,lat,width,height; };
        constexpr Province regions[]={
            {239.,-9.,8.,8.},{247.,1.,7.,8.},{255.,12.,8.,10.},
            {227.,18.,9.,8.},{249.,40.,18.,10.},{145.,23.,13.,13.},
            {157.,9.,13.,8.},{285.,-10.,21.,5.}
        };
        std::vector<Cavern> result;
        result.reserve(caveCount);
        for(unsigned k=0;result.size()<caveCount;++k) {
            auto draw=[k](unsigned salt){return Impact::draw(k+13719,3571*salt);};
            const double p=draw(1);
            const auto& region=regions[p<.24?0:p<.38?1:p<.50?2:p<.60?3:p<.73?4:p<.84?5:p<.91?6:7];
            const double phi=tau*draw(2),r=sqrt(draw(3));
            double lon=deg*(region.lon+region.width*r*cos(phi));
            double lat=deg*(region.lat+region.height*r*sin(phi));
            if(p>.97) { lon=tau*draw(4); lat=asin(.85*(2.*draw(5)-1.)); }
            const auto site=radial(lon,lat);
            const double m=12.5+112.5*pow(draw(6),3.);
            const double major=m*(3.6+5.4*draw(7)),minor=m*(1.55+1.6*draw(8));
            bool overlap=false;
            for(const auto& other:result) {
                const double distance=(major+other.major)/radius;
                if(2.*(1.-site.dot(other.site))<distance*distance) { overlap=true; break; }
            }
            if(overlap) continue;
            const Vec east{-sin(lon),cos(lon),0.};
            result.push_back({site,cross(site,east),east,m,m*(1.15+1.7*draw(9)),
                              major,minor,(draw(10)-.5)*tau,tau*draw(11)});
        }
        return result;
    }();
    return sites;
}

// Only the render thread selects a section. The climate uses the immutable
// planet-wide catalogue directly, irrespective of the selected meridian.
struct CaveCut { int id; double x,offset,north,east; };
inline std::vector<CaveCut> caveCuts;
inline void selectCaves(double lon) {
    caveCuts.clear();
    const Track track(lon);
    const Vec normal=cross(track.a,track.b);
    for(int id=0;id<caveCount;++id) {
        const auto& c=caverns()[id];
        const double off=radius*c.site.dot(normal);
        if(fabs(off)>=c.major) continue;
        const double x=positive(atan2(c.site.dot(track.b),c.site.dot(track.a)))*radius;
        const auto t=track.tangentAt(x);
        caveCuts.push_back({id,x,off,t.dot(c.north),t.dot(c.east)});
    }
}
inline VoidSpan cavityAt(double x) {
    for(const auto& cut:caveCuts) {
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
} // namespace mars
