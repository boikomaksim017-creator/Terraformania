#pragma once
#include "../atmosphere/air.hpp"
#include <cmath>
#include <cstdint>

namespace mars::horizontal {
// The target is the same hydrostatic distribution for gases and sensible
// energy. The fraction sent by a donor is common to its eight levels.
// No gas inventory, energy reservoir or area integral is stored in FP32.
static_assert(layerCount==8);
struct Input {
    float potential,rate; // -g z M / (R T), exchanged fraction per interval
    float temperature[layerCount]; // K
};
struct Result {
    float potential,factor,inverse;
    float cooling[layerCount]; // outgoing heat divided by local capacity, K
    bool valid() const {
        if(!std::isfinite(potential) || !std::isfinite(factor) || !std::isfinite(inverse)
           || factor<=0.f || inverse<=0.f) return false;
        for(float t:cooling) if(!std::isfinite(t) || t<0.f) return false;
        return true;
    }
};
struct Constants {
    uint32_t columns,padding[3];
};
static_assert(sizeof(Input)==40 && sizeof(Result)==44 && sizeof(Constants)==16);
inline Constants constants(unsigned n) { return {n,{}}; }

inline double exponent(const Column& c,double elevation) {
    return -gravity*elevation*Mixture(c.gas).molar()/(gasConstant*c.air);
}
inline double pack(const Column& c,double elevation,double rate,Input& v) {
    const double x=exponent(c,elevation);
    v.potential=float(x);
    v.rate=float(rate);
    for(int j=0;j<layerCount;++j) v.temperature[j]=float(c.layers[j].temperature);
    return x;
}

// An echo checks that the result belongs to this input. The product of
// the two independently evaluated exponentials must be one within the
// roundoff of FP32. Refine the rounded argument with the FP64 remainder.
inline double weight(double x,const Result* r) {
    if(r && r->potential==float(x) && r->factor>0.f && r->inverse>0.f &&
       std::abs(double(r->factor)*r->inverse-1.)<=1.e-6) {
        const double dx=x-r->potential;
        return .5*(double(r->factor)+1./r->inverse)*(1.+dx);
    }
    return std::exp(x);
}
inline double weight(const Column& c,double elevation,const Result* r) {
    return weight(exponent(c,elevation),r);
}

// The FP32 approximation is used only if its effect on the donor is
// bounded by 20 microkelvin and by 0.2 ppm of the exchanged fraction.
// Use the SAME FP64 amount on the two sides of the transfer: multiply by
// the cell area when reducing, then subtract locally before mixing.
inline double exported(const Stratum& l,int j,double rate,const Result* r) {
    const double expected=l.temperature*rate;
    if(r && r->cooling[j]>=0.f && r->cooling[j]<=l.temperature) {
        const double delta=std::abs(r->cooling[j]-expected);
        if(delta<=2.e-5 && delta<=2.e-7*expected)
            return l.capacity()*r->cooling[j];
    }
    return l.heat()*rate;
}
} // namespace mars::horizontal
