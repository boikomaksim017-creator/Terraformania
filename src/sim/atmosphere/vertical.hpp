#pragma once
#include "air.hpp"

namespace mars::vertical {

// Pressure ratios are fixed by the grid. The temperature, gas mixture
// and physical thickness of each volume still change at every solve.
struct LogDepth {
    double edge[layerCount],span[layerCount];
    LogDepth() {
        for(int j=0;j<layerCount;++j) {
            edge[j]=log(sigmaGrid.edge[j]);
            span[j]=j+1==layerCount ? 1. : log(sigmaGrid.edge[j]/sigmaGrid.edge[j+1]);
        }
    }
};
inline const LogDepth logDepth;

// Advection during pressure-coordinate remapping. A donor passes its own
// composition, ice and enthalpy. No temperature profile is imposed.
inline void move(Stratum& src,Stratum& dst,double mass,const Wind* donor=nullptr,Wind* receiver=nullptr) {
    const Mixture a(src.gas),b(dst.gas);
    const double part=mass/a.mass;
    double dissipation=0.;
    if(donor) {
        const double received=part*(a.mass+src.cloud);
        const double original=b.mass+dst.cloud;
        const double f=received/(original+received);
        const double du=donor->east-receiver->east,dv=donor->north-receiver->north;
        dissipation=.5*original*f*(du*du+dv*dv);
        receiver->east+=f*du;
        receiver->north+=f*dv;
    }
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
    dst.temperature+=((src.temperature-dst.temperature)*added+dissipation)/(b.capacity+dst.cloud*soil::waterCp+dst.drops*water::extra+part*a.capacity);
}
inline void remap(Profile& layers,Wind* winds=nullptr) {
    auto transfer=[&](int from,int to,double amount) {
        move(layers[from],layers[to],amount,winds ? winds+from : nullptr,winds ? winds+to : nullptr);
    };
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
        if(fluxes[j]>0.) transfer(j,j+1,fluxes[j]);
    for(int j=layerCount-2;j>=0;--j)
        if(fluxes[j]<0.) transfer(j+1,j,-fluxes[j]);
}

// Poisson law T2/T1 for a reversible displacement of a dry parcel.
inline double adiabatic(const Mixture& mix,double logPressureRatio) {
    return exp(gasConstant*mix.moles/mix.capacity*logPressureRatio);
}

// Solve the conservative tridiagonal system from the top down, then
// back-substitute from the surface. Adjacent volumes exchange an equal
// mass in each direction. Heat transport uses adiabatic displacement.
struct Transport {
    double mass[layerCount],cp[layerCount],ratio[layerCount],flow[layerCount]{};
    double offset[layerCount],slope[layerCount];
    double surface=0.,reference=0.;
    Transport(const Profile& p,double dt,double soil,double contact) {
        double molar[layerCount],t[layerCount],heat[layerCount];
        ratio[0]=1.;
        for(int j=0;j<layerCount;++j) {
            const Mixture a(p[j].gas);
            mass[j]=a.mass;
            cp[j]=(a.capacity+p[j].cloud*soil::waterCp+p[j].drops*water::extra)/a.mass;
            molar[j]=a.molar();
            t[j]=p[j].temperature;
            heat[j]=t[j]*cp[j]*mass[j];
            if(j+1<layerCount) ratio[j+1]=adiabatic(a,-sigmaGrid.logStep[j+1]);
        }
        // Predictor for buoyancy, including contact with the ground.
        const double lowerHeat=mass[0]*cp[0];
        t[0]=(heat[0]+contact*dt*soil)/(lowerHeat+dt*contact);
        for(int j=1;j<layerCount;++j) {
            const double h=gasConstant*.5*(t[j-1]/molar[j-1]+t[j]/molar[j])/gravity;
            const double dz=h*sigmaGrid.logStep[j];
            const double height=-h*logDepth.edge[j];
            const double mixing=.4*height/(1.+.4*height/150.);
            // Density contrast at the receiving pressure, including molar mass.
            const double buoyancy=gravity*(ratio[j]*t[j-1]*molar[j]/(t[j]*molar[j-1])-1.);
            const double frequency2=-buoyancy/dz;
            constexpr double velocity=.2; // assumed unresolved shear velocity, m/s
            const double background=velocity*mixing/
                (1.+fmax(0.,frequency2)*mixing*mixing/(velocity*velocity));
            const double convective=mixing*mixing*sqrt(fmax(0.,-frequency2));
            const double density=mass[j-1]*sigmaGrid.edge[j]/(h*sigmaGrid.part[j-1]);
            flow[j]=dt*(background+convective)*density/dz;
        }
    }
    void solve(Profile& p,double dt,double contact,Wind* winds=nullptr) {
        // Use the gas transport matrix for both components of momentum
        // and for kinetic energy. The variance lost on mixing heats the gas.
        double motion[layerCount][3];
        // Solve for mass fractions of all gases and cloud ice using one
        // factorisation. Incoming and outgoing fluxes cancel at every face.
        double energy[layerCount],link[layerCount],above=0.;
        for(int j=layerCount-1;j>=0;--j) {
            auto& l=p[j];
            energy[j]=mass[j]*cp[j]*l.temperature;
            const double d=mass[j]+above+flow[j];
            link[j]=flow[j]/d;
            if(winds) {
                const double amount=mass[j]+l.cloud;
                motion[j][0]=amount*winds[j].east;
                motion[j][1]=amount*winds[j].north;
                motion[j][2]=.5*amount*winds[j].squared();
                for(int k=0;k<3;++k) {
                    if(j+1<layerCount) motion[j][k]+=flow[j+1]*motion[j+1][k];
                    motion[j][k]/=d;
                }
            }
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
                if(winds) for(int k=0;k<3;++k) motion[j][k]+=link[j]*motion[j-1][k];
                p[j].cloud+=link[j]*p[j-1].cloud;
                p[j].drops+=link[j]*p[j-1].drops;
            }
        }
        // Use the same implicit donor concentrations for mass and heat.
        // Even at equal temperatures, opposite fluxes carry different
        // enthalpy when one parcel contains more vapour or condensate.
        double capacity[layerCount];
        for(int j=0;j<layerCount;++j) {
            auto& l=p[j];
            for(double& v:l.gas) v*=mass[j];
            l.cloud*=mass[j]; l.drops*=mass[j];
            if(winds) {
                const double load=mass[j]+l.cloud;
                winds[j]={mass[j]*motion[j][0]/load,mass[j]*motion[j][1]/load};
                energy[j]+=mass[j]*motion[j][2]-.5*load*winds[j].squared();
            }
            capacity[j]=l.capacity();
            cp[j]=capacity[j]/mass[j];
        }
        // Flux through interface j: up * T_{j-1} - down * T_j.
        // T_j = offset_j + slope_j T_{j-1}. For the first layer
        // T_{-1} is the unknown soil temperature.
        double load=0.,source=0.;
        for(int j=layerCount-1;j>=0;--j) {
            const double cap=capacity[j];
            const double down=j ? flow[j]*cp[j] : dt*contact;
            const double up=j ? flow[j]*cp[j-1]*ratio[j] : dt*contact;
            const double d=cap+load+down;
            offset[j]=(energy[j]+source)/d;
            slope[j]=up/d;
            source=down*offset[j];
            load=up*(cap+load)/d;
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
                                 double ground,double effective,double dt) {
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
inline double condense(Stratum& l,double pressure,const Mixture& m,double sat) {
    const double vapour=l.gas[Vapour];
    const double moleMass=gases[Vapour].molar;
    const double dry=(m.moles-vapour/moleMass)*moleMass;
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
            const double ps=it==0 ? sat : saturationPa(t);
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
inline double condense(Stratum& l,double pressure) {
    return condense(l,pressure,Mixture(l.gas),saturationPa(l.temperature));
}
inline void clouds(Column& c,double dt) {
    const double surface=Mixture(c.gas).pressure();
    double fall=0.,rain=0.,sourceT=0.;
    Wind falling{};
    // Settling is a downward flux, not instantaneous deposition from space.
    for(int j=layerCount-1;j>=0;--j) {
        auto& l=c.layers[j];
        l.cloud+=fall; l.drops+=rain;
        if(fall>0.) {
            const double load=Mixture(l.gas).mass+l.cloud;
            auto& v=c.wind[j];
            const double du=falling.east-v.east,dv=falling.north-v.north;
            const double dissipated=.5*fall*(1.-fall/load)*(du*du+dv*dv);
            v.east+=(fall/load)*du;
            v.north+=(fall/load)*dv;
            l.temperature+=((fall*soil::waterCp+rain*water::extra)*(sourceT-l.temperature)+dissipated)/l.capacity();
        }
        const Mixture initial(l.gas);
        const double moved=condense(l,surface*sigmaGrid.mid[j],initial,saturationPa(l.temperature));
        // After equilibrium a clear layer has no loading to settle.
        // The next layer still undergoes its own phase calculation.
        if(l.cloud==0.) {
            fall=rain=0.;
            continue;
        }
        const double molar=moved==0. ? initial.molar() : Mixture(l.gas).molar();
        const double dz=gasConstant*l.temperature/(gravity*molar)*logDepth.span[j];
        constexpr double settling=.05; // m/s, effective suspended ice speed
        fall=l.cloud*(dt*settling)/(dz+dt*settling);
        rain=fall*(l.drops/l.cloud);
        sourceT=l.temperature;
        falling=c.wind[j];
        l.cloud-=fall; l.drops-=rain;
    }
    if(fall>0.) {
        auto& bottom=c.layers[0];
        bottom.temperature+=.5*fall*falling.squared()/bottom.capacity();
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
inline void equilibrate(Column& c,bool transportWind=false) {
    for(int pass=0;pass<6;++pass) {
        remap(c.layers,transportWind ? c.wind.data() : nullptr);
        double pressure=0.;
        for(auto& l:c.layers) pressure+=Mixture(l.gas).pressure();
        bool changed=false;
        for(int j=0;j<layerCount;++j) {
            auto& l=c.layers[j];
            const double p=pressure*sigmaGrid.mid[j];
            if(p*Mixture(l.gas).fraction(l.gas[Vapour],Vapour)>saturationPa(l.temperature)*(1.+1.e-7)) {
                condense(l,p);
                changed=true;
            }
        }
        if(!changed) break;
    }
    c.collectAir();
}
} // namespace mars::vertical
