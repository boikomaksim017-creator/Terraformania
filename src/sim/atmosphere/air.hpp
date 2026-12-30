#pragma once
#include "../core/astro.hpp"
#include "../materials/matter.hpp"
#include "../water/water.hpp"
#include <array>
#include <cstddef>

namespace mars {
constexpr double gravity=3.71, gasConstant=8.314462618;
constexpr double latentCO2=590000.,latentH2O=water::sublimation, densityCO2=1500.,densityIce=917.;
enum Gas { CO2,N2,Argon,O2,CO,Vapour,H2,CH4,NH3,O3,SO2,gasCount };
enum class PhaseLaw { gas, carbonFrost, waterFrost };
struct Species {
    const wchar_t* name;
    double molar,cp,initial; // kg/mol, J/(kg K), initial mole ratio
    PhaseLaw law;
};
// Reference abundances are normalised on initialisation only. Trace entries
// start empty and can be populated through the same inventory as major gases.
inline constexpr Species gases[]={
    {L"CO₂", .0440095,  736, .951,    PhaseLaw::carbonFrost},
    {L"N₂",  .0280134, 1040, .0259,   PhaseLaw::gas},
    {L"Ar",  .039948,   520, .0194,   PhaseLaw::gas},
    {L"O₂",  .0319988,  920, .00161,  PhaseLaw::gas},
    {L"CO",  .0280101, 1040, .00058,  PhaseLaw::gas},
    {L"H₂O", .0180153, 1860, .00021,  PhaseLaw::waterFrost},
    {L"H₂",  .0020159,14300, 0.,     PhaseLaw::gas},
    {L"CH₄", .016043,  2200, 0.,     PhaseLaw::gas},
    {L"NH₃", .017031,  2100, 0.,     PhaseLaw::gas},
    {L"O₃",  .047998,   920, 0.,     PhaseLaw::gas},
    {L"SO₂", .064066,   640, 0.,     PhaseLaw::gas}
};
static_assert(sizeof gases/sizeof *gases==gasCount);
using Inventory=std::array<double,gasCount>;

struct Mixture {
    double mass=0,moles=0,capacity=0;
    explicit Mixture(const Inventory& kg) {
        for(int i=0;i<gasCount;++i) {
            mass+=kg[i];
            moles+=kg[i]/gases[i].molar;
            capacity+=kg[i]*gases[i].cp;
        }
    }
    double pressure() const { return mass*gravity; }
    double molar() const { return mass/moles; }
    double fraction(double kg,Gas id) const { return (kg/gases[id].molar)/moles; }
    double partial(double kg,Gas id) const { return pressure()*fraction(kg,id); }
};

inline double saturationPa(double t) { return water::sat(t); }
inline double frostPoint(double p) {
    if(p<=0.) return 0.;
    double lo=0.,hi=water::critical;
    for(int i=0;i<23;++i) {
        double mid=.5*(lo+hi);
        if(saturationPa(mid)<p) lo=mid; else hi=mid;
    }
    return .5*(lo+hi);
}
constexpr double dryReferenceK=148.,dryReferencePa=610.;
inline double dryPoint(double partialPa) {
    return partialPa>0. ? 1./(1./dryReferenceK-gasConstant/(latentCO2*gases[CO2].molar)*log(partialPa/dryReferencePa)) : 0.;
}

constexpr int layerCount=8;
// Reference heights set the INITIAL pressure fractions. Actual heights
// follow hydrostatic thickness and change with composition and heat.
struct Sigma {
    double edge[layerCount+1]{},part[layerCount]{},mid[layerCount]{},logStep[layerCount]{};
    Sigma() {
        const double ref[]={0.,10.,100.,1000.,5000.,15000.,50000.,100000.};
        for(int j=0;j<layerCount;++j) edge[j]=exp(-ref[j]/10700.);
        for(int j=0;j<layerCount;++j) {
            part[j]=edge[j]-edge[j+1];
            mid[j]=.5*(edge[j]+edge[j+1]);
            if(j) logStep[j]=log(mid[j-1]/mid[j]);
        }
    }
};
inline const Sigma sigmaGrid;
struct Stratum {
    Inventory gas{};             // kg/m² for this finite volume
    double temperature=205.;     // K, enthalpy per m² = sum(cp*m)*T
    double cloud=0.,drops=0.;   // suspended H2O, liquid subset in kg/m²
    double capacity() const { return Mixture(gas).capacity+cloud*soil::waterCp+drops*water::extra; }
    double heat() const { return capacity()*temperature; }
    double gasHeat() const { return Mixture(gas).capacity*temperature; }

    // Only gas is redistributed by horizontal pressure-level mixing.
    // The local condensate keeps its sensible and latent energy.
    void mixGas(double fraction,const Inventory& incoming,double weight,double energy) {
        const double retained=((1.-fraction)*Mixture(gas).capacity+
                               cloud*soil::waterCp+drops*water::extra)*temperature;
        for(int k=0;k<gasCount;++k)
            gas[k]=(1.-fraction)*gas[k]+weight*incoming[k];
        temperature=(retained+weight*energy)/capacity();
    }
};
using Profile=std::array<Stratum,layerCount>;

struct Column {
    Profile layers{};
    // Cached totals for budgets and old saves. Only layers evolve.
    double pending=0.,sunlight=0.; // seconds and J/m² since last vertical solve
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
    soil::Profile subsurface;
    soil::Strata strata;
    thermal::Bank stones;
    thermal::Weights composition={.4,.2,.2,.2};
    thermal::Frost frost;
    thermal::Ledger meter;
    double boundT=210.;
    double liquid=0.,poolT=water::triple; // surface film, kg/m² and K
    double glacierT=200.; // exposed H2O temperature over the sheet
    double meltArea() const { return sheetMass()>0. ? fraction-(1.-fraction)*expm1(-(ice+liquid)/.032) : 0.; }
    double skinT() const {
        return dry>0. ? ground : ground+meltArea()*(glacierT-ground);
    }
    double& node(int i) { return i ? subsurface.at(i) : ground; }
    double node(int i) const { return i ? subsurface.at(i) : ground; }
    double meanBed(int j) const {
        double t=0.;
        for(int i=soil::first[j];i<soil::first[j+1];++i) t+=node(i)*soil::dz(i);
        return t/soil::width(j);
    }
    double nearAir=205.; // K, lower boundary layer
    double bulk=0.,fraction=0.,loss=0.,core=170.;
    soil::Medium medium(double inertia) const {
        return soil::Medium(inertia,0.,0.,0.,0.,&strata);
    }
    double sheetMass() const { return bulk-loss; }
    double iceCover() const { return 1.-(1.-(sheetMass()>0 ? fraction : 0.))*exp(-ice/.032); }
    double dryCover() const { return 1.-exp(-dry/4.); }
    double waterDepth() const { return (ice+sheetMass())/densityIce; }
    double coverDepth() const { return dry/densityCO2+waterDepth(); }
    thermal::Outgoing footprint() const { return {composition,strata.exposure,coverDepth()}; }
    double albedo(thermal::Outgoing rocks) const {
        const double f=iceCover();
        const double soil=.22+.29*f-.15*(1.-f)*(-expm1(-liquid));
        const double plain=clamp(soil+(.63-soil)*dryCover()-.12*(1.-exp(-dust/.05)),.12,.8);
        return (1.-rocks.area)*plain+(rocks.area-rocks.absorptance);
    }
    double albedo() const { return albedo(footprint()); }
    void collectAir() {
        gas={};
        haze=air=0.;
        double drops=0.;
        for(const auto& l:layers) {
            for(int j=0;j<gasCount;++j) gas[j]+=l.gas[j];
            haze+=l.cloud; drops+=l.drops;
            air+=l.heat();
        }
        air/=Mixture(gas).capacity+haze*soil::waterCp+drops*water::extra;
        nearAir=layers.front().temperature;
    }
    // Only during initialisation and migration. v0.8.1–0.10 used
    // 0.45% of total air heat capacity for the near-surface anomaly.
    void stratify() {
        const double upper=air+(.0045-sigmaGrid.part[0])*(nearAir-air)/(1.-sigmaGrid.part[0]);
        for(int j=0;j<layerCount;++j) {
            auto& l=layers[j];
            for(int k=0;k<gasCount;++k) l.gas[k]=gas[k]*sigmaGrid.part[j];
            l.temperature=j ? upper : nearAir;
            l.cloud=haze*sigmaGrid.part[j]; l.drops=0.;
        }
        air+=.0045*(nearAir-air);
    }
    bool validBase() const {
        for(double v:gas) if(!(v>=0 && v<1.e5)) return false;
        return
            minGround>=70 && minGround<=maxGround && maxGround<2000 &&
            minAir>=70 && minAir<=maxAir && maxAir<2000 && Mixture(gas).mass>0 && ground>=70 && ground<2000 && subsurface.valid() &&
            nearAir>=70 && nearAir<2000 && air>=70 && air<2000 &&
            liquid>=0. && std::isfinite(liquid) && poolT>0. && poolT<2000. && glacierT>0. && glacierT<2000. &&
            dry>=0 && dry<1.e7 && ice>=0 && ice<1.e7 && bound>=0 && bound<1000 &&
            haze>=0 && haze<1000 && loss>=0 && loss<=bulk && core>=70 && core<500 &&
            dust>=0 && dust<1000;
    }
    bool valid() const {
        if(!validBase() || !strata.valid() || !(pending>=0. && pending<120. && sunlight>=0. && std::isfinite(sunlight) && (pending>0. || sunlight==0.))) return false;
        Inventory sum{};
        double energy=0.,cloud=0.,drops=0.;
        for(const auto& l:layers) {
            if(!(l.temperature>0. && l.temperature<2000. && l.drops>=0. && l.drops<=l.cloud && l.cloud<1000.)) return false;
            for(int k=0;k<gasCount;++k) {
                if(!(l.gas[k]>=0. && l.gas[k]<1.e5)) return false;
                sum[k]+=l.gas[k];
            }
            if(!(Mixture(l.gas).mass>0.)) return false;
            energy+=l.heat(); cloud+=l.cloud; drops+=l.drops;
        }
        for(int k=0;k<gasCount;++k)
            if(fabs(sum[k]-gas[k])>1.e-10*(1.+gas[k])) return false;
        return fabs(energy/(Mixture(sum).capacity+cloud*soil::waterCp+drops*water::extra)-air)<1.e-8 &&
            nearAir==layers[0].temperature && fabs(cloud-haze)<1.e-10;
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
        if(!(fabs(balance)<1.e-10) || Mixture(after).mass<=0.) return false;
        // Preserve the vertical distribution of the reactants.
        for(auto& l:layers) {
            const double weight=Mixture(l.gas).mass/Mixture(gas).mass;
            for(int i=0;i<gasCount;++i)
                if(after[i]<gas[i]) l.gas[i]*=after[i]/gas[i];
                else l.gas[i]+=weight*(after[i]-gas[i]);
        }
        collectAir();
        return true;
    }
};

struct AirLayer {
    double temperature,pressure,density,relative,absolute,condensation;
    double mass,volume,energy,base,centre,top;
    Inventory partial{},amount{};
    double waterCloud=0.;
};
inline double surfaceAir(const Column& c,const Mixture&) {
    return c.layers.front().temperature;
}
// Pressure at the mass midpoint. The last volume extends to zero pressure.
inline AirLayer layerAt(const Column& cell,int layer) {
    AirLayer out{};
    double p=0.;
    for(int j=layer;j<layerCount;++j) p+=Mixture(cell.layers[j].gas).pressure();
    double above=p;
    for(int j=layer-1;j>=0;--j) {
        const auto& l=cell.layers[j];
        const Mixture mix(l.gas);
        out.base+=gasConstant*l.temperature/(gravity*mix.molar())*log1p(mix.pressure()/above);
        above+=mix.pressure();
    }
    const auto& l=cell.layers[layer];
    const Mixture mix(l.gas);
    out.temperature=l.temperature;
    out.energy=l.heat();
    out.mass=mix.mass;
    out.pressure=p-.5*mix.pressure();
    const double h=gasConstant*l.temperature/(gravity*mix.molar());
    out.centre=out.base+h*log(p/out.pressure);
    out.top=layer+1==layerCount ? INFINITY : out.base+h*log(p/(p-mix.pressure()));
    out.volume=out.top-out.base;
    out.density=out.pressure/(gravity*h);
    out.amount=l.gas;
    for(int i=0;i<gasCount;++i) out.partial[i]=out.pressure*mix.fraction(l.gas[i],Gas(i));
    const auto water=out.partial[Vapour];
    out.absolute=water*gases[Vapour].molar/(gasConstant*l.temperature)*1.e6;
    out.relative=100.*water/saturationPa(l.temperature);
    out.condensation=frostPoint(water);
    out.waterCloud=l.cloud;
    return out;
}
} // namespace mars
