#pragma once
#include "underground.hpp"

namespace mars::soil {
// Backward Euler for gas diffusion in a vertical stack. Row 0 is the
// finite atmospheric slab. In a wet bed saturation replaces the dry gas
// equation, with d(rho_sat)/dT times the latent temperature response.
inline void diffuse(Column& c,double pressure,double dt) {
    auto& low=c.layers.front();
    const Mixture air(low.gas);
    constexpr int size=beds+1;
    using Row=std::array<double,size>;
    Row temp,volume,total,ice,sat,feedback,cap,link,offset,slope,x,water,heat{};
    temp[0]=low.temperature;
    cap[0]=air.capacity+low.drops*mars::water::extra;
    total[0]=low.gas[Vapour];
    volume[0]=air.moles*gasConstant*temp[0]/pressure;
    // Resistance of the same near-surface film used for the open air,
    // plus the resistance of seasonal frost and the glaciated fraction.
    const double d0=.0003*610./pressure;
    double above=1./.012+(c.dry/densityCO2+c.ice/densityIce)/d0;
    unsigned wet=0;
    for(int i=1;i<size;++i) {
        const int j=i-1;
        const auto& b=c.strata.bed[j];
        const double dz=width(j),t=c.meanBed(j);
        temp[i]=t;
        total[i]=b.water();
        ice[i]=b.ice()+b.liquid;
        cap[i]=b.capacity();
        volume[i]=b.empty(dz);
        const double phi=volume[i]/dz;
        const double d=d0*(t/200.)*sqrt(t/200.)*phi*phi/.16;
        const double half=d>0. ? .5*dz/d : INFINITY;
        link[j]=dt/(above+half);
        if(!j && c.sheetMass()>0. && d>0.) link[j]*=1.-c.fraction+c.fraction*(above+half)/
            (above+half+c.sheetMass()/(densityIce*c.fraction*d0));
        above=half;
        sat[i]=saturationPa(t)*gases[Vapour].molar/(gasConstant*t);
        const double derivative=sat[i]*(latentH2O*gases[Vapour].molar/(gasConstant*t)-1.)/t;
        feedback[i]=derivative*latentH2O/cap[i];
        if(ice[i]>0. || total[i]>volume[i]*sat[i]) wet|=1u<<i;
    }
    link[beds]=0.;
    // Solve the tridiagonal system with the current set of icy beds.
    // Switching to the dry equation spends the remaining ice exactly.
    for(int pass=0;;++pass) {
        double left=0.;
        for(int i=0;i<size;++i) {
            const bool frozen=(wet&(1u<<i))!=0;
            const double a=frozen ? feedback[i] : 1.;
            const double rhs=frozen ? sat[i]+a*(total[i]-ice[i]) : total[i];
            const double diag=(frozen ? 1. : 0.)+a*(volume[i]+link[i]+left*(i ? 1.-slope[i-1] : 1.));
            const double inv=diag>0. ? 1./diag : 0.;
            offset[i]=(rhs+(i ? a*left*offset[i-1] : 0.))*inv;
            slope[i]=a*link[i]*inv;
            left=link[i];
        }
        unsigned next=0;
        for(int i=beds;i>=0;--i) {
            x[i]=offset[i]+(i<beds ? slope[i]*x[i+1] : 0.);
            water[i]=volume[i]*x[i];
        }
        for(int i=1;i<size;++i) {
            if(wet&(1u<<i)) {
                const double amount=total[i]+link[i-1]*(x[i-1]-x[i])+
                    (i<beds ? link[i]*(x[i+1]-x[i]) : 0.);
                if(amount>water[i]) next|=1u<<i;
                water[i]=amount;
            } else if(x[i]>sat[i]-feedback[i]*ice[i]) next|=1u<<i;
        }
        if(next==wet) break;
        // Exact equality at exhaustion can alternate in floating point.
        // On non-convergence leave all reservoirs intact, never book a partial flux.
        if(pass>=2*beds) return;
        wet=next;
    }
    for(int i=0;i<beds;++i) {
        const double moved=link[i]*(x[i]-x[i+1]);
        heat[moved>0. ? i+1 : i]+=moved*waterCp*(temp[i]-temp[i+1]);
    }
    low.temperature+=heat[0]/(cap[0]+waterCp*(low.cloud+water[0]-total[0]));
    low.gas[Vapour]=water[0];
    for(int i=1;i<size;++i) {
        const int j=i-1;
        auto& b=c.strata.bed[j];
        double frozen=(wet&(1u<<i)) ? std::min(water[i]-x[i]*volume[i],(width(j)-b.solid())*rhoIce) : 0.;
        b.vapour=water[i]-frozen;
        // Transport moves vapour, not condensed material. Include its
        // change of gravitational energy when crossing bed boundaries.
        const double dm=water[i]-total[i];
        const double depth=face(first[j])+.5*width(j);
        const double C=cap[i]-b.liquid*mars::water::extra+waterCp*dm;
        const double E=(C+b.liquid*mars::water::extra)*(temp[i]-mars::water::triple)
            +heat[i]+latentH2O*(frozen-ice[i])+b.liquid*mars::water::fusion+gravity*depth*dm;
        // Open pores exchange dry gas with the overlying air. Vapour in
        // the void is a separate finite reservoir. Iterate it against
        // the *new* free volume and temperature at melt or refreeze.
        const double dry=pressure*(1.-air.fraction(total[0],Vapour));
        const double space=width(j)-b.solid();
        const double rv=gasConstant/gases[Vapour].molar;
        const double pv=volume[i]>0. ? b.vapour*rv*temp[i]/volume[i] : saturationPa(temp[i]);
        auto phase=mars::water::partition(C,E,frozen,dry+pv);
        if((frozen>0. && phase.t>=mars::water::melt(dry+pv)) || b.liquid>0.) {
            const double initial=b.vapour;
            double lo=0.,hi=water[i];
            auto balance=[&](double v) {
                const double condensed=water[i]-v;
                const double u=E+(initial-v)*latentH2O;
                phase=mars::water::partition(C,u,condensed,pressure);
                if(phase.t<=0.) return 1.; // more vapour than the available heat permits
                double free=space-(condensed-phase.liquid)/rhoIce-phase.liquid/mars::water::rho;
                const double p=free>0. ? dry+v*rv*phase.t/free : dry+saturationPa(phase.t);
                phase=mars::water::partition(C,u,condensed,p);
                free=space-(condensed-phase.liquid)/rhoIce-phase.liquid/mars::water::rho;
                return v*rv*phase.t-std::max(0.,free)*saturationPa(phase.t);
            };
            if(balance(hi)>0.) {
                for(int pass=0;pass<48;++pass) {
                    const double v=.5*(lo+hi);
                    if(balance(v)>0.) hi=v; else lo=v;
                }
                balance(hi);
            }
            b.vapour=hi;
            frozen=water[i]-hi;
        }
        b.liquid=phase.liquid;
        b.lens=std::min(b.lens,frozen-b.liquid);
        b.pore=frozen-b.liquid-b.lens;
        const double delta=phase.t-temp[i];
        for(int k=first[j];k<first[j+1];++k) c.node(k)+=delta;
    }
}
} // namespace mars::soil
