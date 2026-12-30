#pragma once
#include <array>
#include <cmath>
#include <algorithm>
#include <cstdint>

namespace mars::soil {
// Indices of the first thermal node in each material control volume.
// The boundary between adjacent nodes lies halfway between their centres.
constexpr int beds=12,first[beds+1]={0,4,8,13,18,22,25,27,29,31,33,35,38};
constexpr int bedAt(int node) {
    int i=0;
    while(i+1<beds && node>=first[i+1]) ++i;
    return i;
}
enum Grain { Dust,Sand,Regolith,Basalt,Sediment,grains };
struct Mineral { double density,cp,k,packing; }; // SI, grains vs bulk packing
// Effective values and calibration, see data/STRATA.md
constexpr Mineral mineral[]={
    {2800.,730.,.018,.38},{2900.,740.,.060,.55},{2950.,710.,.13,.53},
    {3050.,720.,2.15,.953},{2700.,790.,1.45,.84}
};
constexpr double rhoIce=917.,waterCp=1860.; // same sensible reference as atmospheric vapour
struct Bed {
    std::array<double,grains> kg{}; // kg / m², including all solid matrix constituents
    double pore=0.,lens=0.,vapour=0.,liquid=0.;
    double ice() const { return pore+lens; }
    double water() const { return ice()+vapour+liquid; }
    double mass() const {
        double m=water();
        for(double v:kg) m+=v;
        return m;
    }
    double capacity() const {
        double c=water()*waterCp+liquid*(4180.-waterCp);
        for(int j=0;j<grains;++j) c+=kg[j]*mineral[j].cp;
        return c;
    }
    double solid() const {
        double v=0.;
        for(int j=0;j<grains;++j) v+=kg[j]/mineral[j].density;
        return v;
    }
    double matrixK(double dz) const {
        double k=0.;
        for(int j=0;j<grains;++j) k+=kg[j]*mineral[j].k/(mineral[j].density*mineral[j].packing);
        return k/dz;
    }
    double empty(double dz) const { return std::max(0.,dz-solid()-ice()/rhoIce-liquid/1000.); }
    bool valid(double dz) const {
        for(double v:kg) if(!(v>=0.)) return false;
        return pore>=0. && liquid>=0. && lens>=0. && vapour>=0. && std::isfinite(water()) &&
               solid()>0. && solid()+water()/rhoIce<=dz*(1.+1.e-9);
    }
};
struct Strata {
    std::array<Bed,beds> bed{};
    double calibration=1.; // dry TES contact factor, preserved across excavation
    double stone=210.,exposure=.02; // K and projected fraction
    uint32_t drive=0; // bit i connects beds i and i+1
    double work=0.; // cumulative J/m² intercepted for excavation
    double ice() const {
        double s=0.;
        for(auto& b:bed) s+=b.ice();
        return s;
    }
    double water() const {
        double s=0.;
        for(auto& b:bed) s+=b.water();
        return s;
    }
    bool valid() const;
};
// Contact with a finite thermal mass. The conductance remaining after
// elimination of the recipient also works with a multi-contact implicit solve.
struct Reservoir {
    double& t;
    double capacity;
    double reduced(double k,double dt) const { return k/(1.+dt*k/capacity); }
    double exchange(Reservoir other,double k,double dt) const {
        const double q=(other.t-t)*dt*reduced(other.reduced(k,dt),dt);
        t+=q/capacity;
        other.t-=q/other.capacity;
        return q;
    }
};
} // namespace mars::soil
