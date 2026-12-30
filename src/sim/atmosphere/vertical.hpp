#pragma once
#include "air.hpp"

namespace mars::vertical {

// Advection during pressure-coordinate remapping. A donor passes its own
// composition, ice and enthalpy. No temperature profile is imposed.
inline void move(Stratum& src,Stratum& dst,double mass) {
    const Mixture a(src.gas),b(dst.gas);
    const double part=mass/a.mass;
    for(int k=0;k<gasCount;++k) {
        const double sent=part*src.gas[k];
        src.gas[k]-=sent;
        dst.gas[k]+=sent;
    }
    const double ice=part*src.cloud,drops=part*src.drops;
    src.drops-=drops; dst.drops+=drops;
    src.cloud-=ice;
    dst.cloud+=ice;
    const double added=part*a.capacity+ice*soil::waterCp+drops*water::extra;
    dst.temperature+=(src.temperature-dst.temperature)*added/(b.capacity+dst.cloud*soil::waterCp+dst.drops*water::extra+part*a.capacity);
}
inline void remap(Profile& layers) {
    double mass[layerCount],sum=0.;
    for(int j=0;j<layerCount;++j) sum+=mass[j]=Mixture(layers[j].gas).mass;
    // Sweep surplus up, then supply deficits from above. Work in
    // cumulative mass coordinates so intermediate layers cannot empty.
    double fluxes[layerCount-1],surplus=0.;
    for(int j=0;j<layerCount-1;++j) {
        surplus+=mass[j]-sum*sigmaGrid.part[j];
        fluxes[j]=surplus;
    }
    // A flux may cross more than one thin layer in a single long step.
    // Inward flows precede outward flows at a local maximum of divergence.
    for(int j=0;j<layerCount-1;++j)
        if(fluxes[j]>0.) move(layers[j],layers[j+1],fluxes[j]);
    for(int j=layerCount-2;j>=0;--j)
        if(fluxes[j]<0.) move(layers[j+1],layers[j],-fluxes[j]);
}

// Poisson law T2/T1 for a reversible displacement of a dry parcel.
inline double adiabatic(const Mixture& mix,double logPressureRatio) {
    return exp(gasConstant*mix.moles/mix.capacity*logPressureRatio);
}

constexpr double shear=.2,mixingSlope=.4,mixingLimit=150.; // m/s, dimensionless, m

// The device returns kg/m² for each face. Check against the current
// buoyancy, using the stable or convective relation in double precision.
// The convective term is a square root. Two inverse square-root Newton
// corrections remove FP32 error without dividing by the tiny anomaly
// at a neutral face. A failed check takes the original CPU expression.
inline bool refineFlow(double prediction,double frequency2,double mixing,double transfer,double& flow) {
    if(!(prediction>0. && transfer>0.)) return false;
    const double base=shear*mixing*transfer;
    if(frequency2>=0.) {
        const double denominator=1.+frequency2*mixing*mixing/(shear*shear);
        const double error=1.-prediction*denominator/base;
        if(std::abs(error)>1.e-5) return false;
        const double corrected=prediction*(1.+error)*(1.+error*error);
        if(!(std::abs(corrected*denominator-base)<=2.e-15*base)) return false;
        flow=corrected;
    } else {
        const double scale=mixing*mixing*transfer,target=-frequency2*scale*scale;
        double x=prediction-base;
        if(!(x>0. && std::abs(x*x-target)<1.e-4*target)) return false;
        const double ratio=x*x/target;
        const double factor=1.5-.5*ratio;
        x*=factor*(1.5-.5*ratio*factor*factor);
        if(!(std::abs(x*x-target)<=2.e-15*target)) return false;
        flow=base+x;
    }
    return true;
}

// Solve the conservative tridiagonal system from the top down, then
// back-substitute from the surface. Adjacent volumes exchange an equal
// mass in each direction. Heat transport uses adiabatic displacement.
struct Transport {
    double mass[layerCount],cp[layerCount],ratio[layerCount],flow[layerCount]{};
    double offset[layerCount],slope[layerCount];
    double surface=0.,reference=0.;
    Transport(const Profile& p,double dt,double soil,double contact,const float* prediction=nullptr) {
        double molar[layerCount],t[layerCount],heat[layerCount];
        for(int j=0;j<layerCount;++j) {
            const Mixture a(p[j].gas);
            mass[j]=a.mass;
            cp[j]=(a.capacity+p[j].cloud*soil::waterCp+p[j].drops*water::extra)/a.mass;
            molar[j]=a.molar();
            t[j]=p[j].temperature;
            heat[j]=t[j]*cp[j]*mass[j];
            ratio[j]=j ? adiabatic(Mixture(p[j-1].gas),-sigmaGrid.logStep[j]) : 1.;
        }
        // Predictor for buoyancy, including contact with the ground.
        const double lowerHeat=mass[0]*cp[0];
        t[0]=(heat[0]+contact*dt*soil)/(lowerHeat+dt*contact);
        for(int j=1;j<layerCount;++j) {
            const double h=gasConstant*.5*(t[j-1]/molar[j-1]+t[j]/molar[j])/gravity;
            const double dz=h*sigmaGrid.logStep[j];
            const double height=-h*log(sigmaGrid.edge[j]);
            const double mixing=mixingSlope*height/(1.+mixingSlope*height/mixingLimit);
            // Density contrast at the receiving pressure, including molar mass.
            const double buoyancy=gravity*(ratio[j]*t[j-1]*molar[j]/(t[j]*molar[j-1])-1.);
            const double frequency2=-buoyancy/dz;
            const double density=mass[j-1]*sigmaGrid.edge[j]/(h*sigmaGrid.part[j-1]);
            if(prediction && refineFlow(prediction[j-1],frequency2,mixing,dt*density/dz,flow[j])) continue;
            const double background=shear*mixing/
                (1.+fmax(0.,frequency2)*mixing*mixing/(shear*shear));
            const double convective=mixing*mixing*sqrt(fmax(0.,-frequency2));
            flow[j]=dt*(background+convective)*density/dz;
        }
    }
    void solve(Profile& p,double dt,double contact) {
        // Solve for mass fractions of all gases and cloud ice using one
        // factorisation. Incoming and outgoing fluxes cancel at every face.
        double energy[layerCount],link[layerCount],above=0.;
        for(int j=layerCount-1;j>=0;--j) {
            auto& l=p[j];
            energy[j]=mass[j]*cp[j]*l.temperature;
            const double d=mass[j]+above+flow[j];
            link[j]=flow[j]/d;
            for(int k=0;k<gasCount;++k) {
                if(j+1<layerCount) l.gas[k]+=flow[j+1]*p[j+1].gas[k];
                l.gas[k]/=d;
            }
            if(j+1<layerCount) l.cloud+=flow[j+1]*p[j+1].cloud;
            l.cloud/=d;
            if(j+1<layerCount) l.drops+=flow[j+1]*p[j+1].drops;
            l.drops/=d;
            above=flow[j]*(mass[j]+above)/d;
        }
        for(int j=0;j<layerCount;++j) {
            if(j) {
                for(int k=0;k<gasCount;++k) p[j].gas[k]+=link[j]*p[j-1].gas[k];
                p[j].cloud+=link[j]*p[j-1].cloud;
                p[j].drops+=link[j]*p[j-1].drops;
            }
        }
        // Flux through interface j: G_j (ratio_j T_{j-1} - T_j).
        // T_j = offset_j + slope_j T_{j-1}. For the first layer
        // T_{-1} is the unknown soil temperature.
        double load=0.,source=0.;
        for(int j=layerCount-1;j>=0;--j) {
            auto& l=p[j];
            for(double& v:l.gas) v*=mass[j];
            l.cloud*=mass[j]; l.drops*=mass[j];
            const double cap=l.capacity();
            const double coupling=j ? flow[j]*.5*(cp[j-1]+cp[j]) : dt*contact;
            const double d=cap+load+coupling;
            offset[j]=(energy[j]+source)/d;
            slope[j]=coupling*ratio[j]/d;
            source=coupling*offset[j];
            load=coupling*ratio[j]*(cap+load)/d;
        }
        surface=load/dt;
        reference=load>0. ? source/load : 0.;
    }
    void finish(Profile& p,double soil) const {
        for(int j=0;j<layerCount;++j) {
            soil=offset[j]+slope[j]*soil;
            p[j].temperature=soil;
        }
    }
};

// Implicit adsorption isotherm. The equilibrium inventory of soil is
// 0.38 kg/m² times the FINAL relative saturation at the ground. Solving
// for both reservoirs together avoids exhausting the shallow air volume.
constexpr double bindingCapacity=.38,bindingTime=8.*solSeconds,waterTime=6000.;
inline double adsorb(double bound,double vapour,double saturated,double cover,double dt) {
    constexpr double capacity=bindingCapacity;
    const double contact=dt*(1.-cover);
    if(!contact) return 0.;
    const double rate=contact/(bindingTime+contact);
    const double plateau=rate*(capacity-bound);
    if(!std::isfinite(saturated)) return -rate*bound;
    const double linear=rate*(capacity*vapour-bound*saturated)/(saturated+rate*capacity);
    return fmin(plateau,linear);
}

// Signed surface fluxes (kg/m² per step), positive towards the ground.
// Solve the vapour balance with the surface temperature AFTER latent heat
// exchange. A warm ice patch cools as it sublimes, reducing its own flux.
struct SurfaceWater {
    double frost,bound;
    double total() const { return frost+bound; }
};
inline SurfaceWater surfaceWater(const Column& c,double vapour,double kgPerPa,
                                 double ground,double effective,double dt,double seed=NAN) {
    const double cover=c.dryCover();
    const double rate=dt/(dt+waterTime); // finite transfer time in the surface layer
    const double heat=latentH2O/effective;
    auto flux=[&](double net) {
        const double target=kgPerPa*saturationPa(ground+heat*net);
        double frost=rate*(vapour-target);
        if(frost<0.) {
            const double demand=-frost*(1.-cover);
            // Loose frost is used first. Only the glacier-covered area
            // can supply additional water after the frost runs out.
            frost=-fmin(demand,c.ice+fmin(c.sheetMass(),demand*c.fraction));
        }
        return SurfaceWater{frost,adsorb(c.bound,vapour-frost,target,cover,dt)};
    };
    // Net deposition decreases with temperature. Its value at zero
    // feedback brackets the root with zero. Use a safeguarded secant.
    SurfaceWater result=flux(0.);
    double x=0.,residual=result.total(),next=residual;
    double lo=fmin(0.,next),hi=fmax(0.,next);
    if(seed>lo && seed<hi) next=seed;
    for(int it=0;it<48 && fabs(heat*residual)>1.e-9;++it) {
        result=flux(next);
        const double diff=result.total()-next;
        if(diff>0.) lo=next; else hi=next;
        const double trial=diff==residual ? next : next-diff*(next-x)/(diff-residual);
        x=next;
        residual=diff;
        next=it<6 && trial>lo && trial<hi ? trial : .5*(lo+hi);
    }
    return result;
}

// Water vapour in saturation equilibrium with suspended ice. Use the
// latent heat solution, never a floor on the displayed temperature.
inline double condense(Stratum& l,double pressure) {
    const Mixture m(l.gas);
    const double vapour=l.gas[Vapour];
    const double moleMass=gases[Vapour].molar;
    const double dry=(m.moles-vapour/moleMass)*moleMass;
    const double sat=saturationPa(l.temperature);
    if(!l.cloud && vapour*pressure<=sat*(dry+vapour)) return 0.;
    const double C=m.capacity+l.cloud*soil::waterCp;
    const double heat=latentH2O/C;
    if(l.drops>0. || l.temperature+vapour*heat>=water::melt(pressure)) {
        const double E=C*(l.temperature-water::triple)+l.drops*water::offset(l.temperature);
        auto state=[&](double q) {
            return water::partition(C,E+q*latentH2O,l.cloud+q,pressure);
        };
        double lo=-l.cloud,hi=vapour;
        const double exhausted=pressure*(vapour-lo)/(dry+vapour-lo);
        if(exhausted<=saturationPa(state(lo).t)) hi=lo;
        for(int i=0;i<48 && lo<hi;++i) {
            const double q=.5*(lo+hi);
            const double pv=pressure*(vapour-q)/(dry+vapour-q);
            if(pv>saturationPa(state(q).t)) lo=q; else hi=q;
        }
        const auto final=state(hi);
        l.cloud+=hi;
        l.drops=final.liquid;
        l.temperature=final.t;
        l.gas[Vapour]-=hi;
        return hi;
    }
    auto excess=[&](double amount) {
        return (vapour-amount)*pressure-
               saturationPa(l.temperature+amount*heat)*(dry+vapour-amount);
    };
    double lo=-l.cloud,hi=vapour;
    if(lo<0. && excess(lo)<=0.) hi=lo;
    else {
        // Tight analytical brackets from saturation at the original T.
        if(pressure>sat) {
            double diff=vapour-dry*sat/(pressure-sat);
            if(diff>=0.) { lo=0.; hi=diff; }
            else { lo=fmax(lo,diff); hi=0.; }
        }
        // A safeguarded Newton iteration for the vapour balance.
        double x=0.;
        for(int it=0;it<28;++it) {
            const double t=l.temperature+x*heat;
            const double ps=saturationPa(t);
            const double e=(vapour-x)*pressure-ps*(dry+vapour-x);
            if(fabs(e)<1.e-10*ps*(dry+vapour-x)) { hi=x; break; }
            if(e>0.) lo=x; else hi=x;
            const double slope=t>273.15 ? 17.502*(273.15-32.18)/((t-32.18)*(t-32.18)) :
                                        5723.265/(t*t)+3.53068/t-.00728332;
            const double deriv=ps-pressure-ps*slope*heat*(dry+vapour-x);
            x-=e/deriv;
            if(!(x>lo && x<hi)) x=.5*(lo+hi);
        }
    }
    const double amount=hi;
    l.cloud+=amount;
    l.gas[Vapour]-=amount;
    l.temperature+=amount*heat;
    return amount;
}
inline void clouds(Column& c,double dt) {
    const double surface=Mixture(c.gas).pressure();
    double fall=0.,rain=0.,sourceT=0.;
    // Settling is a downward flux, not instantaneous deposition from space.
    for(int j=layerCount-1;j>=0;--j) {
        auto& l=c.layers[j];
        l.cloud+=fall; l.drops+=rain;
        if(fall>0.) l.temperature+=(fall*soil::waterCp+rain*water::extra)*(sourceT-l.temperature)/l.capacity();
        condense(l,surface*sigmaGrid.mid[j]);
        const Mixture mix(l.gas);
        const double dz=gasConstant*l.temperature/(gravity*mix.molar())*
            (j+1==layerCount ? 1. : log(sigmaGrid.edge[j]/sigmaGrid.edge[j+1]));
        constexpr double settling=.05; // m/s, effective suspended ice speed
        fall=l.cloud*(dt*settling)/(dz+dt*settling);
        rain=l.cloud>0.?fall*(l.drops/l.cloud):0.;
        sourceT=l.temperature;
        l.cloud-=fall; l.drops-=rain;
    }
    if(fall>0.) {
        const double prior=c.waterDepth();
        if(rain>0.) {
            c.poolT+=(sourceT-c.poolT)*rain/(c.liquid+rain);
            c.liquid+=rain;
        }
        c.ice+=fall-rain;
        c.frost.water.resize(prior,c.waterDepth(),sourceT);
    }
}
// Remapping can carry moist air into a colder level. Re-equilibrate
// supersaturated volumes, including pressure and latent heating.
inline void equilibrateRemapped(Column& c,const double* first=nullptr) {
    for(int pass=0;pass<6;++pass) {
        if(pass) remap(c.layers);
        double pressure=0.;
        for(auto& l:c.layers) pressure+=Mixture(l.gas).pressure();
        bool changed=false;
        for(int j=0;j<layerCount;++j) {
            auto& l=c.layers[j];
            const double p=pressure*sigmaGrid.mid[j];
            const double pv=p*Mixture(l.gas).fraction(l.gas[Vapour],Vapour);
            // Only the first set of temperatures is current. Resolve the
            // phase decision on the CPU near the supersaturation boundary.
            double sat=pass==0 && first ? first[j] : saturationPa(l.temperature);
            if(pass==0 && first && (!(sat>0.) || !std::isfinite(sat) ||
                    fabs(pv-sat*(1.+1.e-7))<=1.e-10*sat)) sat=saturationPa(l.temperature);
            if(pv>sat*(1.+1.e-7)) {
                condense(l,p);
                changed=true;
            }
        }
        if(!changed) break;
    }
    c.collectAir();
}
inline void equilibrate(Column& c) {
    remap(c.layers);
    equilibrateRemapped(c);
}
} // namespace mars::vertical
