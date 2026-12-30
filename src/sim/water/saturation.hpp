#pragma once
#ifndef __CUDACC_RTC__
#include <cmath>
#endif

// Shared FP64 saturation curve (Pa) for remapped air and phase changes.
// Coefficients and range of applicability are documented in data/WATER.md.
namespace mars::water {
constexpr double triple=273.16,pt=611.657,critical=647.096,pc=22.064e6;
constexpr double coldLimit=110.,iceA=9.550426,iceB=5723.265,iceC=3.53068,iceD=.00728332;
inline double sat(double t) {
    if(!(t>0.)) return 0.;
    if(t<triple) {
        if(t<coldLimit) { // IAPWS sublimation release
            const double x=t/triple;
            return pt*exp((-21.2144006*pow(x,.003333333333)+27.3203819*pow(x,1.20666667)
                -6.10598130*pow(x,1.70333333))/x);
        }
        return exp(iceA-iceB/t+iceC*log(t)-iceD*t);
    }
    if(t>=critical) {
#ifdef __CUDACC_RTC__
        return __longlong_as_double(0x7ff0000000000000LL);
#else
        return INFINITY;
#endif
    }
    const double x=1.-t/critical,y=sqrt(x);
    return pc*exp(critical/t*x*(-7.85951783+1.84408259*y+x*x*(-11.7866497+
         22.6807411*y+x*(-15.9618719+1.80122502*pow(x,3.5)))));
}
} // namespace mars::water
