#pragma once
#include "glacier.hpp"
#include "space.hpp"
#include <algorithm>
#ifdef _MSC_VER
#include <execution>
#endif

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
            // Annual radiative equilibrium as a seed. Sample equal time
            // intervals of the orbit, without an altitude temperature offset.
            double incoming=0.;
            for(int month=0;month<24;++month) {
                const Sun season((month+.5)*year/24.);
                incoming+=season.flux*dayMean(s.normal,season)/24.;
            }
            c.dry=420.*smooth((lat-58.+plateau*.3)/21.)+4000.*polar*smooth((-lat-84.)/5.);
            c.bound=.043+.32*smooth((fabs(lat)-31.)/39.);
            c.ground=pow(incoming*(1.-c.albedo())/(ir::emissivity*ir::sigma),.25);
            c.core=c.ground;
            if(c.dry>0) c.ground=dryPoint(Mixture(c.gas).partial(c.gas[CO2],CO2));
            c.air=c.ground;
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
    // Diagnostic column. Start from the regional substrate and project the
    // mixed gas inventory hydrostatically to the actual MOLA elevation.
    // Re-solve one local sol against the current regional free atmosphere;
    // a camera or a panel can never create extra mass in the global grid.
    Column local(Vec point,double seconds) const {
        const double lon=point.longitude(),lat=point.latitude();
        const int index=cellIndex(lon,lat);
        const Site& cell=grid()[index];
        Column c=cells[index];
        const Mixture mix(c.gas);
        const double dz=atlas.elevation(lon,lat)-cell.elevation;
        const double ratio=exp(-gravity*dz*mix.molar()/(gasConstant*c.air));
        for(auto& gas:c.gas) gas*=ratio;
        const double ti=atlas.thermalInertia(lon,lat);
        const double mantle=polarSample(sheet.h,point)*(c.bulk>0. ? c.sheetMass()/c.bulk : 0.);
        c.bulk=mantle*densityIce;
        c.loss=0.;
        c.fraction=mantle>0. ? 1. : 0.;
        const double duration=fmin(seconds,solSeconds);
        c.ground=c.dry>0. ? dryPoint(Mixture(c.gas).partial(c.gas[CO2],CO2)) : c.substrate;
        c.nearAir=c.air;
        c.observe(surfaceAir(c,Mixture(c.gas)),true);
        double start=seconds-duration;
        const int steps=int(ceil(duration/(solSeconds/96.)));
        const double dt=steps ? duration/steps : 0.;
        double hour=Sun(start).hour(lon);
        for(int i=0;i<steps;++i) {
            const Sun sun(start+(i+.5)*dt);
            const double cosZenith=fmax(0.,point.dot(sun.dir));
            const double light=cosZenith*sun.flux*Sky(sun).transmission(point);
            exchange(c,light,dt,ti>0. ? ti : cell.inertia);
            c.air=cells[index].air;
            double nextHour=Sun(start+(i+1)*dt).hour(lon);
            c.observe(surfaceAir(c,Mixture(c.gas)),nextHour<hour);
            hour=nextHour;
        }
        return c;
    }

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
    static void exchange(Column& c,double solarFlux,double dt,double inertia=207.,bool update=true) {
        Mixture mix(c.gas);
        const auto lw=ir::evaluate(c,mix,update);
        // Background solar absorption by suspended dust (grey). Do not
        // scale this with bulk gas mass or count thermal lines as sunlight.
        constexpr double absorption=.07;
        // Thermal admittance for a periodic half-space: I sqrt(omega/2).
        // One half skin depth for the surface, 3 skin depths below it.
        // Match the thermal inertia of a snow/ice mantle progressively
        // over one diffusion depth, independently of its optical albedo.
        const double diffusion=sqrt(2.*solSeconds/tau);
        const double water=c.fraction+(1.-c.fraction)*(-expm1(-c.ice*1600./(1800.*diffusion)));
        const double dry=-expm1(-c.dry*850./(750.*diffusion));
        const double active=((1.-water)*inertia+water*1800.)*(1.-dry)+750.*dry;
        const double skin=.5*active*diffusion,deep=3.*active*diffusion;
        const double conductivity=active/diffusion;
        const double k=conductivity*deep/(deep+dt*conductivity);
        const double pressureFactor=sqrt(mix.pressure()/610.);
        const double lower=.56*pressureFactor,upper=.19*pressureFactor;
        const double nearHeat=.0045*mix.capacity;
        const double airHeat=mix.capacity-nearHeat;
        const double g=c.ground,t=c.air,n=c.nearAir;
        const double groundLoss=ir::emissivity*ir::flux(g)/g;
        const double airLoss=lw.airLoss()/t;
        // Eliminate the deep slab and low air temperature increments
        // from the backward Euler system. All internal fluxes cancel.
        const double nn=nearHeat+dt*(lower+upper);
        const double gn=dt*lower/nn,an=dt*upper/nn;
        const double qn=lower*(g-n)+upper*(t-n);
        const double qg=solarFlux*(1.-absorption)*(1.-c.albedo())-groundLoss*g+
                        lw.toGround()+lower*(n-g)+k*(c.substrate-g)+gn*qn;
        const double qa=solarFlux*absorption+lw.absorbed-lw.airLoss()+upper*(n-t)+an*qn;
        const double gg=skin+dt*(4.*groundLoss+k+lower*(1.-gn));
        const double aa=airHeat+dt*(4.*airLoss+upper*(1.-an));
        const double ga=dt*(4.*lw.toGround()/t+upper*gn),ag=dt*(4.*lw.absorbed/g+lower*an);
        const double effective=gg-ga*ag/aa;
        double next=g+dt*(qg+ga*qa/aa)/effective;
        // Limit CO2 exchange both by available energy and by local stocks.
        const double freeze=dryPoint(mix.partial(c.gas[CO2],CO2));
        double moved=fmax(-c.dry,(freeze-next)*effective/latentCO2);
        // Heavy deposition lowers the frost point itself. Solve the coupled
        // pressure/latent heat equilibrium rather than losing all the gas.
        if(moved>0. || (moved<0. && -moved<c.dry)) {
            double lo=moved>0. ? 0. : moved,hi=moved>0. ? fmin(c.gas[CO2],moved) : 0.;
            for(int i=0;i<15;++i) {
                const double m=.5*(lo+hi),moles=(c.gas[CO2]-m)/gases[CO2].molar;
                const double pp=gravity*(mix.mass-m)*moles/(mix.moles-m/gases[CO2].molar);
                if(next+m*latentCO2/effective<dryPoint(pp)) lo=m; else hi=m;
            }
            moved=.5*(lo+hi);
        }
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
        const uint64_t start=uint64_t(round((mid-.5*dt)/6.));
        const uint64_t end=start+uint64_t(round(dt/6.));
        double daily[gridH]{},weight[cellCount]{},areaSum=0.;
        if(average) for(int y=0;y<gridH;++y) daily[y]=dayMean(sites[y*gridW].normal,sun);
        // Each column has its own inventory. All area integrals below
        // still run in a fixed order, including on multicore machines.
        auto solve=[&](Column& c) {
            const int i=int(&c-cells.data());
            const auto& s=sites[i];
            const double cosine=average ? daily[i/gridW] : fmax(0.,s.normal.dot(sun.dir));
            // Stagger absorption updates between cells, independent of frame rate.
            const uint64_t offset=(i*37)%100;
            exchange(c,fmax(0.,sun.flux*cosine-loss[i]),dt,s.inertia,
                     (start+offset)/100!=(end+offset)/100);
            const auto local=Mixture(c.gas);
            weight[i]=exp(-gravity*s.elevation*local.molar()/(gasConstant*c.air));
        };
#ifdef _MSC_VER
        std::for_each(std::execution::par,cells.begin(),cells.end(),solve);
#else
        std::for_each(cells.begin(),cells.end(),solve);
#endif
        for(int i=0;i<cellCount;++i) {
            const auto& s=sites[i];
            const auto& c=cells[i];
            areaSum+=s.area*weight[i];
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
        for(double& v:total) v/=areaSum;
        for(int i=0;i<cellCount;++i) {
            auto& c=cells[i];
            auto& gas=c.gas;
            const double localCapacity=Mixture(gas).capacity;
            // Each gas carries sensible heat out at its local temperature.
            const double retained=localCapacity-exported(gas);
            for(int j=0;j<gasCount;++j)
                gas[j]+=(total[j]*weight[i]-gas[j])*(j==Vapour ? wetRate : dryRate);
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
