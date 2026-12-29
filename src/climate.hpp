#pragma once
#include "glacier.hpp"
#include "space.hpp"

namespace mars {
struct Budget {
    double escaped=0.;
    Inventory gas{};
    double dry=0,ice=0,soil=0,cloud=0,dryArea=0,iceArea=0;
    double cap[2]{},waterCap[2]{},area[2]{};
    double carbon() const { return gas[CO2]+dry; }
    double water() const { return gas[Vapour]+ice+soil+cloud; }
    double meanPressure() const { return Mixture(gas).pressure()/planetArea; }
};

inline double dayMean(Vec n,const Sun& sun) {
    const double s=n.z*sun.dir.z;
    const double c=sqrt(fmax(0.,(1.-n.z*n.z)*(1.-sun.dir.z*sun.dir.z)));
    if(s>=c) return s;
    if(s<=-c) return 0.;
    const double halfDay=acos(-s/c);
    return 2.*(s*halfDay+c*sin(halfDay))/tau;
}

// Integral of the penumbra over a plane normal to sunlight is the
// projected moon area. Bin that power along the moving track, not a
// full-cell eclipse at the midpoint. Neglect grazing partial footprints.
inline void eclipseLoss(double mid,double dt,double* loss) {
    const int samples=int(ceil(dt/45.));
    for(int k=0;k<samples;++k) {
        const Sun sun(mid+dt*((k+.5)/samples-.5));
        const Sky sky(sun);
        for(int i=0;i<2;++i) {
            Vec p{};
            if(!sky.footprint(i,p)) continue;
            const int j=cellIndex(p.longitude(),p.latitude());
            const double r=moons[i].meanRadius;
            loss[j]+=sun.flux*(.5*tau*r*r)/(samples*grid()[j].area);
        }
    }
}

struct Climate {
    SpaceHistory history;
    std::vector<Column> cells;
    Glacier sheet;
    Climate():cells(cellCount) {
        sheet.collect(cells);
        const auto& sites=grid();
        double total=0;
        for(const auto& item:gases) total+=item.molar*item.initial;
        for(int i=0;i<cellCount;++i) {
            const auto& s=sites[i];
            Column& c=cells[i];
            const double lat=s.normal.latitude()/deg;
            for(int j=0;j<gasCount;++j)
                c.gas[j]=625./gravity*s.weight*gases[j].initial*gases[j].molar/total;
            // Initial deposits at northern spring equinox, never applied again.
            const double plateau=(s.elevation*.001+(lat>0 ? 3.75 : -3.25));
            const double polar=smooth((fabs(lat)-77.)/5.)*smooth(.54+plateau*1.35);
            c.core=175.-8.*s.normal.z*s.normal.z-.001*s.elevation;
            c.dry=420.*smooth((lat-58.+plateau*.3)/21.)+4000.*polar*smooth((-lat-84.)/5.);
            c.bound=.043+.32*smooth((fabs(lat)-31.)/39.);
            c.ground=217.-60.*s.normal.z*s.normal.z-.001*s.elevation;
            if(c.dry>0) c.ground=dryPoint(Mixture(c.gas).partial(c.gas[CO2],CO2));
            c.air=202.+.48*(c.ground-205.);
            c.substrate=c.ground;
            c.nearAir=c.air;
            // A cold start partitions initial water between air and surface.
            auto mixture=Mixture(c.gas);
            double cold=fmin(c.air,c.ground);
            double excess=fmax(0.,c.gas[Vapour]-saturationPa(cold)*gases[Vapour].molar/(gravity*mixture.molar()));
            c.gas[Vapour]-=excess;
            c.ice+=excess;
            c.observe(c.nearAir,true);
        }
    }

    const Column& at(Vec p) const { return cells[cellIndex(p.longitude(),p.latitude())]; }
    Budget budget() const {
        Budget b;
        b.escaped=history.escaped;
        const auto& sites=grid();
        for(int i=0;i<cellCount;++i) {
            const auto& c=cells[i];
            const auto& s=sites[i];
            const int pole=s.normal.z>0 ? 0 : 1;
            const double a=s.area;
            for(int j=0;j<gasCount;++j) b.gas[j]+=a*c.gas[j];
            b.dry+=a*c.dry;
            const double frozen=c.ice+c.sheetMass();
            b.ice+=a*frozen;
            b.soil+=a*c.bound;
            b.cloud+=a*c.haze;
            if(c.dry>=1.) b.dryArea+=a;
            const double covered=c.ice>=1. ? 1. : (c.sheetMass()>0 ? c.fraction : 0.);
            b.iceArea+=a*covered;
            if(fabs(s.normal.z)>=.70710678) {
                b.cap[pole]+=a*c.dry;
                b.waterCap[pole]+=a*frozen;
                b.area[pole]+=a*(c.dry>=1. ? 1. : covered);
            }
        }
        return b;
    }

    // Energy per unit area. Linearised thermal radiation and sensible exchange
    // are implicit to keep the diurnal cycle stable at accelerated time scales.
    static void exchange(Column& c,double solarFlux,double dt) {
        constexpr double sigma=5.670374419e-8, surfaceEmissivity=.95;
        Mixture mix(c.gas);
        const double ir=1.-exp(-mix.depth);
        const double absorption=.07+.07*ir;
        // Four coupled heat reservoirs. Capacities J/(m² K), conductances
        // W/(m² K). The thin surface exchanges heat with a deeper slab.
        // Frost affects reflectance long before it can store much heat.
        const double icy=saturate(c.fraction+c.ice/40.+c.dry/100.);
        const double skin=11500.+75000.*icy,deep=90000.+85000.*icy;
        const double conductivity=1.30+2.7*icy;
        const double k=conductivity*deep/(deep+dt*conductivity);
        const double pressureFactor=sqrt(mix.pressure()/610.);
        const double lower=.56*pressureFactor,upper=.19*pressureFactor;
        const double nearHeat=.0045*mix.capacity;
        const double airHeat=mix.capacity-nearHeat;
        const double g=c.ground,t=c.air,n=c.nearAir;
        const double groundLoss=surfaceEmissivity*sigma*g*g*g;
        const double airLoss=ir*sigma*t*t*t;
        // Eliminate the deep slab and low air temperature increments
        // from the backward Euler system. All internal fluxes cancel.
        const double nn=nearHeat+dt*(lower+upper);
        const double gn=dt*lower/nn,an=dt*upper/nn;
        const double qn=lower*(g-n)+upper*(t-n);
        const double qg=solarFlux*(1.-absorption)*(1.-c.albedo())-groundLoss*g+
                        airLoss*t+lower*(n-g)+k*(c.substrate-g)+gn*qn;
        const double qa=solarFlux*absorption+ir*groundLoss*g-2.*airLoss*t+upper*(n-t)+an*qn;
        const double gg=skin+dt*(4.*groundLoss+k+lower*(1.-gn));
        const double aa=airHeat+dt*(8.*airLoss+upper*(1.-an));
        const double ga=dt*(4.*airLoss+upper*gn),ag=dt*(4.*ir*groundLoss+lower*an);
        const double effective=gg-ga*ag/aa;
        double next=g+dt*(qg+ga*qa/aa)/effective;
        // Limit CO2 exchange both by available energy and by local stocks.
        const double freeze=dryPoint(mix.partial(c.gas[CO2],CO2));
        double moved=clamp((freeze-next)*effective/latentCO2,-c.dry,.8*c.gas[CO2]);
        c.dry+=moved;
        c.gas[CO2]-=moved;
        next+=moved*latentCO2/effective;

        // Thin near-surface moisture reservoir, distinct from bulk water ice.
        // Transfer water by mass, including latent heat and shielding by CO2.
        const Mixture updated(c.gas);
        const double factor=gases[Vapour].molar/(gravity*updated.molar());
        const double target=factor*saturationPa(next);
        const double rate=dt/(dt+6000.);
        double change=(c.gas[Vapour]-target)*rate;
        if(change<0) {
            const double limit=.000002*dt;
            const double available=fmin(c.ice+fmin(c.sheetMass(),limit*c.fraction),limit)*(1.-c.dryCover());
            change=fmax(change,-available);
        }
        // Sublimate loose frost before eroding the underlying sheet.
        const double eroded=fmax(0.,-change-c.ice);
        c.loss=fmin(c.bulk,c.loss+eroded);
        c.ice=fmax(0.,c.ice+change);
        c.gas[Vapour]-=change;
        const double soilGoal=.38*saturate(c.gas[Vapour]/fmax(1.e-12,target));
        const double bind=clamp((soilGoal-c.bound)*(dt/(dt+8.*solSeconds))*(1.-c.dryCover()),
                                -c.bound,c.gas[Vapour]*.2);
        c.bound+=bind;
        c.gas[Vapour]-=bind;
        c.ground=next+(change+bind)*latentH2O/effective;
        c.substrate+=dt*k*(c.ground-c.substrate)/deep;
        c.air=t+(dt*qa+ag*(c.ground-g))/aa;
        c.nearAir=n+dt*qn/nn+gn*(c.ground-g)+an*(c.air-t);
        c.core+=(c.ground-c.core)*dt/(dt+50.*year);

        // Airborne ice is a reservoir for future cloud transport. Settle it
        // locally. Supersaturation can persist briefly during rapid cooling.
        double fog=(c.gas[Vapour]-factor*saturationPa(c.air))*dt/(dt+1800.);
        fog=clamp(fog,-c.haze,c.gas[Vapour]);
        c.haze+=fog;
        c.gas[Vapour]-=fog;
        c.air+=fog*latentH2O/aa;
        const double fall=c.haze*dt/(dt+12000.);
        c.haze-=fall;
        c.ice+=fall;
    }

    void advance(double mid,double dt,bool average=false) {
        const auto& sites=grid();
        const Sun sun(mid);
        double loss[cellCount]{};
        if(!average) eclipseLoss(mid,dt,loss);
        history.impacts=Impact::countAt(uint64_t(round((mid+dt*.5)/6.)));
        // Reset each longitude's measured extrema when its local sol starts.
        bool midnight[gridW]{};
        const double before=Sun(mid-dt*.5).dir.longitude();
        const double after=Sun(mid+dt*.5).dir.longitude();
        for(int x=0;x<gridW;++x) {
            const double noon=(x+.5)*tau/gridW+tau*.5;
            midnight[x]=positive(noon-after)<positive(noon-before);
        }
        Inventory total{};
        double energy=0,capacity=0;
        // Preserve the relaxation timescale across calendar and hourly steps.
        // Mixing the entire column in under a sol overheats the winter pole.
        const double dryRate=-expm1(-dt/(solSeconds*2.5));
        const double wetRate=-expm1(-dt/(solSeconds*3.));
        auto exported=[&](const Inventory& gas) {
            return dryRate*Mixture(gas).capacity+(wetRate-dryRate)*gas[Vapour]*gases[Vapour].cp;
        };
        double daily[gridH]{};
        if(average) for(int y=0;y<gridH;++y) daily[y]=dayMean(sites[y*gridW].normal,sun);
        for(int i=0;i<cellCount;++i) {
            const auto& s=sites[i];
            auto& c=cells[i];
            const double cosine=average ? daily[i/gridW] : fmax(0.,s.normal.dot(sun.dir));
            exchange(c,fmax(0.,sun.flux*cosine-loss[i]),dt);
            const double shipped=s.area*exported(c.gas);
            capacity+=shipped;
            energy+=shipped*c.air;
            for(int j=0;j<gasCount;++j) total[j]+=s.area*c.gas[j];
        }
        // Unresolved horizontal circulation. Relax each gas toward its own
        // area-normalised barometric distribution without creating gas.
        const double meanTemp=energy/capacity;
        // O2-equivalent sink, drawn proportionally from the mixed column.
        // Debit only the representable change, including at the 6 s step.
        const double escape=total[O2]>0. ? fmin(1.,escapeRate(sun)*dt/total[O2]) : 0.;
        double removed=0.;
        for(double& v:total) v/=planetArea;
        for(int i=0;i<cellCount;++i) {
            auto& c=cells[i];
            auto& gas=c.gas;
            const double localCapacity=Mixture(gas).capacity;
            // Each gas carries sensible heat out at its local temperature.
            const double retained=localCapacity-exported(gas);
            for(int j=0;j<gasCount;++j)
                gas[j]+=(total[j]*sites[i].weight-gas[j])*(j==Vapour ? wetRate : dryRate);
            const double previous=gas[O2];
            gas[O2]-=previous*escape;
            removed+=(previous-gas[O2])*sites[i].area;
            Mixture mix(gas);
            c.air=(retained*c.air+(mix.capacity-retained)*meanTemp)/mix.capacity;
            // The transported mix can be supersaturated in polar night.
            // Solve for saturation including latent heating.
            double excess=gas[Vapour]-saturationPa(c.air)*gases[Vapour].molar/(gravity*mix.molar());
            if(excess>0) {
                double remaining=gas[Vapour];
                for(int k=0;k<3;++k) {
                    double temp=c.air+(gas[Vapour]-remaining)*latentH2O/mix.capacity;
                    remaining=fmin(gas[Vapour],saturationPa(temp)*gases[Vapour].molar/(gravity*mix.molar()));
                }
                double condensed=gas[Vapour]-remaining;
                c.haze+=condensed;
                c.air+=condensed*latentH2O/mix.capacity;
                gas[Vapour]=remaining;
            }
            c.observe(surfaceAir(c,excess>0 ? Mixture(c.gas) : mix),midnight[i%gridW]);
        }
        history.escaped+=removed;
    }
};
} // namespace mars
