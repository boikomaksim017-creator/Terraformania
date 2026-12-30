#pragma once
#include "../soil/strata.hpp"

// Pure H2O. All pressures are absolute Pa, temperatures K. The common
// sensible heat reference of ice and vapour is retained for old worlds.
// See data/WATER.md for coefficients, applicability and approximations.
namespace mars::water {
constexpr double triple=273.16,pt=611.657,critical=647.096,pc=22.064e6;
constexpr double fusion=333550.,cp=4180.,extra=cp-soil::waterCp,rho=1000.;
constexpr double sublimation=2834000.;
inline double melt(double pressure) { return triple-7.42e-8*(pressure-pt); }
// Enthalpy of liquid above the same mass of ice at t.
inline double offset(double t) { return fusion+extra*(t-triple); }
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
    if(t>=critical) return INFINITY;
    const double x=1.-t/critical,y=sqrt(x);
    return pc*exp(critical/t*x*(-7.85951783+1.84408259*y+x*x*(-11.7866497+
         22.6807411*y+x*(-15.9618719+1.80122502*pow(x,3.5)))));
}
inline double boiling(double p) {
    if(p<pt || p>=pc) return NAN;
    double lo=triple,hi=critical;
    for(int i=0;i<38;++i) {
        const double t=.5*(lo+hi);
        if(sat(t)>p) hi=t; else lo=t;
    }
    return .5*(lo+hi);
}
struct State { double t,liquid; };
// Invert enthalpy in a finite control volume. C counts all water as
// ice. E is relative to that same volume at the triple point, all solid.
inline State partition(double C,double E,double mass,double pressure) {
    const double m=melt(pressure);
    const double liquid=pressure<pt ? 0. :
        std::min(mass,std::max(0.,(E-C*(m-triple))/offset(m)));
    return {triple+(E-fusion*liquid)/(C+extra*liquid),liquid};
}
struct Change { double t,liquid,added; };
// Implicit evaporation/condensation and boiling. The donor carries its
// sensible heat. Positive q deposits water. Pressure and the actual
// partial pressure at the new gas inventory are supplied by the caller.
template<class Gas> inline Change contact(double C,double t,double ice,double liquid,
        double ta,double vapor,double room,double conductance,Gas gas,double predicted=NAN) {
    const double total=ice+liquid;
    const double E=C*(t-triple)+liquid*offset(t);
    auto trial=[&](double q) {
        const auto p=gas(q);
        const double add=std::max(0.,q)*soil::waterCp;
        return partition(C+add,E+sublimation*q+add*(ta-triple),total+q,p.total);
    };
    auto residual=[&](double q,State state) {
        const auto p=gas(q);
        const double s=sat(state.t);
        // No equilibrium condensed surface above its boiling or
        // sublimation curve. Evaporation itself cools the surface.
        if(s>p.total) return std::min(conductance*(p.partial-s)-q,conductance*(p.total-s));
        return conductance*(p.partial-s)-q;
    };
    const auto zero=trial(0.);
    double r=residual(0.,zero);
    if((r<=0. && total==0.) || r==0.) return {zero.t,zero.liquid,0.};
    double lo=r<0.?-total:0.,hi=r>0.?std::min(vapor,room):0.;
    // Bracket against the measured FP64 partial pressure after CO2
    // exchange and thaw. A valid interior root estimate may replace the
    // far endpoint only when the two residuals have opposite signs.
    // A pressure interval spanning the triple point can switch the
    // condensed branch discontinuously. Retain the original path there.
    const bool interior=predicted>lo && predicted<hi && conductance>1.e-8 &&
                        (gas(lo).total<pt || gas(hi).total>pt);
    double x=interior ? predicted : (r<0.?lo:hi);
    auto a=trial(x);
    double f=residual(x,a);
    if(interior && ((r<0. && f<0.) || (r>0. && f>0.))) {
        if(std::abs(f)<std::abs(r)) {
            if(f<0.) hi=x; else lo=x;
            r=f;
        }
        x=r<0.?lo:hi;
        a=trial(x);
        f=residual(x,a);
    }
    if((r<0. && f<=0.) || (r>0. && f>=0.)) return {a.t,a.liquid,x};
    double last=r<0. ? hi : lo,prev=r;
    for(int it=0;it<52;++it) {
        if(f>0.) lo=x; else hi=x;
        const double sec=x-f*(x-last)/(f-prev);
        last=x; prev=f;
        x=it<8 && sec>lo && sec<hi ? sec : .5*(lo+hi);
        a=trial(x);
        f=residual(x,a);
        // Absolute kg tolerances are unsafe at retreating edges. Bound
        // temperature error even for fractional ice footprints.
        const double tolerance=std::min(1.e-14*(1.+fabs(x)),1.e-8*C/sublimation);
        if(fabs(f)<=tolerance || hi-lo<=tolerance) break;
    }
    return {a.t,a.liquid,x};
}
struct Pressure { double total,partial; };
} // namespace mars::water
