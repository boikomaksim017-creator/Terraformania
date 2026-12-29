#pragma once
#include "atlas.hpp"
#include "air.hpp"

namespace mars {
constexpr int gridW=120,gridH=60,cellCount=gridW*gridH;
constexpr double planetArea=2.*tau*radius*radius;
struct Site {
    Vec normal;
    double area,elevation,weight;
};

inline int cellIndex(double longitude,double latitude) {
    int x=int(positive(longitude)*gridW/tau)%gridW;
    int y=int(clamp((.25-latitude/tau)*gridW,0.,gridH-1.));
    return y*gridW+x;
}

inline const std::vector<Site>& grid() {
    static const std::vector<Site> sites=[] {
        std::vector<Site> result(cellCount);
        const double da=tau/gridW;
        double total=0;
        for(int i=0;i<cellCount;++i) {
            double lon=da*(i%gridW+.5),lat=tau*.25-da*(i/gridW+.5);
            double z=0;
            if(!atlas.samples.empty()) {
                for(int u=-1;u<=1;++u) for(int v=-1;v<=1;++v)
                    z+=atlas.elevation(lon+u*da/3.,lat+v*da/3.)/9.;
            }
            double a=radius*radius*da*(sin(lat+.5*da)-sin(lat-.5*da));
            double weight=exp(-z/10700.);
            result[i]={radial(lon,lat),a,z,weight};
            total+=weight*a;
        }
        for(auto& site:result) site.weight*=planetArea/total;
        return result;
    }();
    return sites;
}

struct Budget {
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

struct Climate {
    std::vector<Column> cells;
    Climate():cells(cellCount) {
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
            c.ice=densityIce*polar*(lat>0 ? 700. : 850.);
            c.dry=420.*smooth((lat-58.+plateau*.3)/21.)+4000.*polar*smooth((-lat-84.)/5.);
            c.bound=.043+.32*smooth((fabs(lat)-31.)/39.);
            c.ground=217.-60.*s.normal.z*s.normal.z-.001*s.elevation;
            if(c.dry>0) c.ground=dryPoint(Mixture(c.gas).partial(c.gas[CO2],CO2));
            c.air=202.+.48*(c.ground-205.);
            // A cold start partitions initial water between air and surface.
            auto mixture=Mixture(c.gas);
            double cold=fmin(c.air,c.ground);
            double excess=fmax(0.,c.gas[Vapour]-saturationPa(cold)*gases[Vapour].molar/(gravity*mixture.molar()));
            c.gas[Vapour]-=excess;
            c.ice+=excess;
        }
    }

    const Column& at(Vec p) const { return cells[cellIndex(p.longitude(),p.latitude())]; }
    Budget budget() const {
        Budget b;
        const auto& sites=grid();
        for(int i=0;i<cellCount;++i) {
            const auto& c=cells[i];
            const auto& s=sites[i];
            const int pole=s.normal.z>0 ? 0 : 1;
            const double a=s.area;
            for(int j=0;j<gasCount;++j) b.gas[j]+=a*c.gas[j];
            b.dry+=a*c.dry;
            b.ice+=a*c.ice;
            b.soil+=a*c.bound;
            b.cloud+=a*c.haze;
            if(c.dry>=1.) b.dryArea+=a;
            if(c.ice>=1.) b.iceArea+=a;
            if(fabs(s.normal.z)>=.70710678) {
                b.cap[pole]+=a*c.dry;
                b.waterCap[pole]+=a*c.ice;
                if(c.dry>=1. || c.ice>=1.) b.area[pole]+=a;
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
        // Effective sensible heat conductance of the thin surface air, W/(m² K).
        const double coupling=.14*sqrt(mix.pressure()/610.);
        const double groundHeat=88000.+48000.*c.iceCover()+22000.*c.dryCover();
        const double airHeat=mix.capacity;
        double g=c.ground,t=c.air;
        const double g3=g*g*g,t3=t*t*t;
        const double groundLoss=surfaceEmissivity*sigma*g3;
        const double airLoss=ir*sigma*t3;
        const double qg=solarFlux*(1.-absorption)*(1.-c.albedo())-groundLoss*g+
                        airLoss*t+coupling*(t-g);
        const double qa=solarFlux*absorption+ir*groundLoss*g-2.*airLoss*t-coupling*(t-g);
        const double gg=groundHeat+dt*(4.*groundLoss+coupling);
        const double aa=airHeat+dt*(8.*airLoss+coupling);
        const double ga=dt*(4.*airLoss+coupling),ag=dt*(4.*ir*groundLoss+coupling);
        const double effective=gg-ga*ag/aa;
        double next=g+dt*(qg+ga*qa/aa)/effective;
        // Limit CO2 exchange both by available energy and by local stocks.
        const double freeze=dryPoint(mix.partial(c.gas[CO2],CO2));
        double moved=clamp((freeze-next)*effective/latentCO2,-c.dry,.8*c.gas[CO2]);
        c.dry+=moved;
        c.gas[CO2]-=moved;
        next+=moved*latentCO2/effective;
        c.air=t+(dt*qa+ag*(next-g))/aa;

        // Thin near-surface moisture reservoir, distinct from bulk water ice.
        // Transfer water by mass, including latent heat and shielding by CO2.
        const Mixture updated(c.gas);
        const double factor=gases[Vapour].molar/(gravity*updated.molar());
        const double target=factor*saturationPa(next);
        const double rate=dt/(dt+6000.);
        double change=(c.gas[Vapour]-target)*rate;
        if(change<0) {
            const double available=fmin(c.ice,.000002*dt)*(1.-c.dryCover());
            change=fmax(change,-available);
        }
        c.ice+=change;
        c.gas[Vapour]-=change;
        const double soilGoal=.38*saturate(c.gas[Vapour]/fmax(1.e-12,target));
        const double bind=clamp((soilGoal-c.bound)*(dt/(dt+8.*solSeconds))*(1.-c.dryCover()),
                                -c.bound,c.gas[Vapour]*.2);
        c.bound+=bind;
        c.gas[Vapour]-=bind;
        c.ground=next+(change+bind)*latentH2O/effective;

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
            exchange(c,sun.flux*cosine,dt);
            const double shipped=s.area*exported(c.gas);
            capacity+=shipped;
            energy+=shipped*c.air;
            for(int j=0;j<gasCount;++j) total[j]+=s.area*c.gas[j];
        }
        // Unresolved horizontal circulation. Relax each gas toward its own
        // area-normalised barometric distribution without creating gas.
        const double meanTemp=energy/capacity;
        for(double& v:total) v/=planetArea;
        for(int i=0;i<cellCount;++i) {
            auto& c=cells[i];
            auto& gas=c.gas;
            const double localCapacity=Mixture(gas).capacity;
            // Each gas carries sensible heat out at its local temperature.
            const double retained=localCapacity-exported(gas);
            for(int j=0;j<gasCount;++j)
                gas[j]+=(total[j]*sites[i].weight-gas[j])*(j==Vapour ? wetRate : dryRate);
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
        }
    }
};
} // namespace mars
