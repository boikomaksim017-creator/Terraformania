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
    cap[0]=air.capacity;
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
        ice[i]=b.ice();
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
        const double frozen=(wet&(1u<<i)) ? std::min(water[i]-x[i]*volume[i],ice[i]+rhoIce*volume[i]) : 0.;
        b.vapour=water[i]-frozen;
        b.lens=std::min(b.lens,frozen);
        b.pore=frozen-b.lens;
        const double delta=(heat[i]+latentH2O*(frozen-ice[i]))/(cap[i]+waterCp*(water[i]-total[i]));
        for(int k=first[j];k<first[j+1];++k) c.node(k)+=delta;
    }
}
} // namespace mars::soil
