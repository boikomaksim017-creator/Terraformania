#pragma once
#include "astro.hpp"
#include <array>
#include <cstddef>

namespace mars {
constexpr double gravity=3.71, gasConstant=8.314462618;
constexpr double latentCO2=590000.,latentH2O=2834000., densityCO2=1500.,densityIce=917.;
enum Gas { CO2,N2,Argon,O2,CO,Vapour,H2,CH4,NH3,O3,SO2,gasCount };
enum class PhaseLaw { gas, carbonFrost, waterFrost };
struct Species {
    const wchar_t* name;
    double molar,cp,opacity,initial; // kg/mol, J/(kg K), effective grey m²/kg, mole ratio
    PhaseLaw law;
};
// Reference abundances are normalised on initialisation only. Trace entries
// start empty and can be populated through the same inventory as major gases.
inline constexpr Species gases[]={
    {L"CO₂", .0440095,  736,.00075,.951,    PhaseLaw::carbonFrost},
    {L"N₂",  .0280134, 1040,0.,    .0259,   PhaseLaw::gas},
    {L"Ar",  .039948,   520,0.,    .0194,   PhaseLaw::gas},
    {L"O₂",  .0319988,  920,0.,    .00161,  PhaseLaw::gas},
    {L"CO",  .0280101, 1040,.0001, .00058,  PhaseLaw::gas},
    {L"H₂O", .0180153, 1860,.25,   .00021,  PhaseLaw::waterFrost},
    {L"H₂",  .0020159,14300,0.,     0.,     PhaseLaw::gas},
    {L"CH₄", .016043,  2200,.08,    0.,     PhaseLaw::gas},
    {L"NH₃", .017031,  2100,.1,     0.,     PhaseLaw::gas},
    {L"O₃",  .047998,   920,.1,     0.,     PhaseLaw::gas},
    {L"SO₂", .064066,   640,.05,    0.,     PhaseLaw::gas}
};
static_assert(sizeof gases/sizeof *gases==gasCount);
using Inventory=std::array<double,gasCount>;

struct Mixture {
    double mass=0,moles=0,capacity=0,depth=0;
    explicit Mixture(const Inventory& kg) {
        for(int i=0;i<gasCount;++i) {
            mass+=kg[i];
            moles+=kg[i]/gases[i].molar;
            capacity+=kg[i]*gases[i].cp;
            depth+=kg[i]*gases[i].opacity;
        }
    }
    double pressure() const { return mass*gravity; }
    double molar() const { return mass/moles; }
    double fraction(double kg,Gas id) const { return (kg/gases[id].molar)/moles; }
    double partial(double kg,Gas id) const { return pressure()*fraction(kg,id); }
};

// Murphy & Koop (2005), pressure over ice in Pa. Continue above freezing
// with an approximation over liquid water for warm daytime air.
inline double saturationPa(double t) {
    t=clamp(t,110.,374.);
    if(t>273.15) return 611.21*exp(17.502*(t-273.15)/(t-32.18));
    return exp(9.550426-5723.265/t+3.53068*log(t)-.00728332*t);
}
inline double frostPoint(double p) {
    double lo=110.,hi=374.;
    for(int i=0;i<23;++i) {
        double mid=.5*(lo+hi);
        if(saturationPa(mid)<p) lo=mid; else hi=mid;
    }
    return .5*(lo+hi);
}
inline double dryPoint(double partialPa) {
    return 1./(1./148.-gasConstant/(latentCO2*gases[CO2].molar)*log(fmax(partialPa,.0001)/610.));
}

struct Column {
    Inventory gas{}; // kg/m² in the entire atmospheric column
    double ground=210.,air=205.,dry=0.,ice=0.,bound=0.,haze=0.,dust=0.;
    // Seasonal frost is separate from the perennial reservoir. bulk and
    // fraction are derived from the sheet; loss is pending sublimation (kg/m²).
    double minGround=210.,maxGround=210.,minAir=205.,maxAir=205.;
    void observe(double lowAir,bool reset) {
        minGround=reset ? ground : fmin(minGround,ground);
        maxGround=reset ? ground : fmax(maxGround,ground);
        minAir=reset ? lowAir : fmin(minAir,lowAir);
        maxAir=reset ? lowAir : fmax(maxAir,lowAir);
    }
    double substrate=210.,nearAir=205.; // K, subsurface and lower boundary layer
    double bulk=0.,fraction=0.,loss=0.,core=170.;
    double sheetMass() const { return bulk-loss; }
    double iceCover() const { return 1.-(1.-(sheetMass()>0 ? fraction : 0.))*exp(-ice/.032); }
    double dryCover() const { return 1.-exp(-dry/4.); }
    double albedo() const {
        const double soil=.22+.29*iceCover();
        return clamp(soil+(.63-soil)*dryCover()-.12*(1.-exp(-dust/.05)),.12,.8);
    }
    bool valid() const {
        for(double v:gas) if(!(v>=0 && v<1.e5)) return false;
        return minGround>=70 && minGround<=maxGround && maxGround<500 &&
            minAir>=70 && minAir<=maxAir && maxAir<500 && gas[CO2]>.0001 && ground>=70 && ground<500 && substrate>=70 && substrate<500 &&
            nearAir>=70 && nearAir<500 && air>=70 && air<500 &&
            dry>=0 && dry<1.e7 && ice>=0 && ice<1.e7 && bound>=0 && bound<1000 &&
            haze>=0 && haze<1000 && loss>=0 && loss<=bulk && core>=70 && core<500 &&
            dust>=0 && dust<1000;
    }
    // A future reaction supplies stoichiometric changes in mol/m². All
    // reactants must be available and the closed gas mass must balance.
    bool react(const Inventory& deltaMoles) {
        auto after=gas;
        double balance=0;
        for(int i=0;i<gasCount;++i) {
            double change=deltaMoles[i]*gases[i].molar;
            if(!(after[i]+change>=0)) return false;
            after[i]+=change;
            balance+=change;
        }
        if(!(fabs(balance)<1.e-10) || after[CO2]<=.0001) return false;
        gas=after;
        return true;
    }
};

inline constexpr double boundaries[]={0.,10.,100.,1000.,5000.,15000.,50000.,100000.};
constexpr int layerCount=8;
struct AirLayer {
    double temperature,pressure,density,relative,absolute,condensation;
    double mass,volume,energy; // per unit area, last bin uses effective height
    Inventory partial{},amount{};
    double eastWind=0,northWind=0,waterCloud=0,dryCloud=0,aerosol=0;
};
// Lower boundary air follows the daily surface forcing. The excess over
// the column temperature decays on an effective 45 m mixing scale.
inline double surfaceAir(const Column& c,const Mixture& mix) {
    if(c.nearAir>=c.air) return c.nearAir;
    const double water=mix.partial(c.gas[Vapour],Vapour);
    return water>saturationPa(c.nearAir) ? frostPoint(water) : c.nearAir;
}
// Diagnostic hydrostatic layers. Pressure and temperature are reported at
// the lower boundary. Mixing ratios are shared until vertical transport exists.
inline AirLayer layerAt(const Column& cell,int layer) {
    const Mixture mix(cell.gas);
    double p=mix.pressure(),t=0,dp=0,dz=0;
    for(int j=0;j<=layer;++j) {
        const double z=boundaries[j];
        t=j==0 ? surfaceAir(cell,mix) :
           fmax(128.,cell.air+(cell.nearAir-cell.air)*exp(-z/45.)-.00145*z);
        // Approximate saturated lapse limit for the diagnostic profile.
        if(j>0) t=fmax(t,frostPoint(p*mix.fraction(cell.gas[Vapour],Vapour)));
        const double scale=gasConstant*t/(gravity*mix.molar());
        dz=j+1<layerCount ? boundaries[j+1]-boundaries[j] : scale;
        dp=j+1<layerCount ? p*(1.-exp(-dz/scale)) : p;
        if(j!=layer) p-=dp;
    }
    AirLayer out{};
    out.temperature=t; out.pressure=p;
    out.mass=dp/gravity;
    out.density=p*mix.molar()/(gasConstant*t);
    out.volume=dz;
    out.energy=out.mass*mix.capacity*t/mix.mass;
    for(int i=0;i<gasCount;++i) {
        out.partial[i]=p*mix.fraction(cell.gas[i],Gas(i));
        out.amount[i]=out.mass*cell.gas[i]/mix.mass;
    }
    const double water=out.partial[Vapour];
    out.absolute=water*gases[Vapour].molar/(gasConstant*t)*1.e6;
    out.relative=100.*water/saturationPa(t);
    out.condensation=frostPoint(water);
    out.waterCloud=cell.haze*out.mass/mix.mass;
    return out;
}
} // namespace mars
