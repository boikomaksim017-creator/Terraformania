#pragma once
#include "../atmosphere/radiation.hpp"
#include "../atmosphere/vertical.hpp"
#include <cstdint>
#include <cmath>

namespace mars::spectral { struct Input; struct Trace; }
namespace mars::down { struct Input; struct Result; }
namespace mars::thermalgpu { struct Input; struct Result; }
namespace mars::horizontal { struct Input; struct Result; }
namespace mars::co2 {
constexpr unsigned tileCapacity=7200;
// Wire layout shared with column.hlsl. One packet per completed column,
// independent of the presence of dry ice. No persistent inventory on GPU.
constexpr unsigned iterations=22, prefix=14;
constexpr uint32_t bins=1u<<prefix, none=UINT32_MAX;
static_assert(layerCount==8 && ir::bands==12 && ir::planckSize==601);
struct Constants {
    float molar,gravity,latent,gasConstant;
    float referenceK,referencePa,sigma,emissivity;
    float latentWater,bindCapacity,bindTime,waterTime;
    float tMin,tMax,triple,criticalP;
    float reservedA,reservedB,iceA,iceB;
    float iceC,iceD;
    uint32_t steps,leading;
    uint32_t columns,padding[3];
};
inline Constants constants(unsigned n) {
    return {float(gases[CO2].molar),float(gravity),float(latentCO2),float(gasConstant),
            float(dryReferenceK),float(dryReferencePa),float(ir::sigma),float(ir::emissivity),
            float(latentH2O),float(vertical::bindingCapacity),float(vertical::bindingTime),float(vertical::waterTime),
            float(water::coldLimit),float(water::critical),float(water::triple),float(water::pc),0.f,0.f,
            float(water::iceA),float(water::iceB),float(water::iceC),float(water::iceD),iterations,prefix,n,{}};
}
struct Input {
    float gas,mass,moles,endpoint; // kg/m², kg/m², mol/m², signed kg/m²
    float dt,slope,radiating,forcing; // s, W/(m² K), emissivity, W/m²
    float surface,vapour,kgPerPa,cover;
    float frost,sheet,fraction,bound;
    float extraIR,conduct,reference; // W/m², W/(m² K), K
    uint32_t search;
    float beam[ir::bands]; // downward spectral flux (W/m²)
    float offset[layerCount],link[layerCount],capacity[layerCount];
    float absorb[layerCount*ir::bands];
};
struct Result {
    uint32_t interval;
    float dryT,frost,bound; // K and signed water transfers (kg/m²)
    float surface,outgoing,sensible,space; // K, W/m²
    float heating[layerCount]; // upward pass, W/m²
    bool valid() const {
        if(interval>=bins || !std::isfinite(dryT) || !std::isfinite(frost) ||
           !std::isfinite(bound) || !std::isfinite(surface) || !std::isfinite(outgoing) ||
           !std::isfinite(sensible) || !std::isfinite(space)) return false;
        for(float v:heating) if(!std::isfinite(v)) return false;
        return true;
    }
};
static_assert(sizeof(Constants)==112 && sizeof(Input)==608 && sizeof(Result)==64);
enum class Status { ready, unavailable, memory, shader, device, invalid };
struct Times {
    uint64_t bytes=0,skipped=0,download=0;
    unsigned passes=0;
    double upload=0.,wait=0.,read=0.,compute=-1.; // wall ms, GPU timestamp ms if supported
};
struct Backend {
    virtual ~Backend()=default;
    virtual unsigned capacity() const noexcept { return tileCapacity; }
    virtual bool spectraOnDevice() const noexcept { return false; }
    virtual Status beginSpectral(const spectral::Input*,const spectral::Trace*,down::Result*,unsigned,Times&) noexcept {
        return Status::unavailable;
    }
    virtual bool saturationOnDevice() const noexcept { return false; }
    virtual Status equilibrium(const double*,double*,unsigned,Times&) noexcept {
        return Status::unavailable;
    }
    virtual bool pipeline() const noexcept { return false; }
    // beginDown borrows its output until endDown. No other dispatch may
    // use this device while the readback is outstanding.
    virtual Status beginDown(const down::Input*,down::Result*,unsigned,Times&) noexcept {
        return Status::unavailable;
    }
    virtual Status endDown(Times&) noexcept { return Status::ready; }
    virtual Status thermal(const thermalgpu::Input*,thermalgpu::Result*,unsigned,Times&) noexcept {
        return Status::unavailable;
    }
    virtual Status horizontal(const horizontal::Input*,horizontal::Result*,unsigned,Times&) noexcept {
        return Status::unavailable;
    }
    virtual bool resident() const noexcept { return false; }
    virtual Status columns(const Input* in,Result* out,unsigned n,Times& times) noexcept {
        return dispatch(in,out,n,times);
    }
    virtual Status dispatch(const Input* in,Result* out,unsigned count,Times& times) noexcept=0;
};

struct Equation {
    double gas,mass,moles,dt,slope,radiating,forcing;
    // At and beyond exhaustion the solution is fixed before any dispatch.
    double amount=0.;
    bool search=false;

    double cost(double t) const {
        return dt*(slope*t+radiating*ir::flux(t)-forcing);
    }
    double derivative(double t) const {
        return dt*(slope+4.*radiating*ir::sigma*t*t*t);
    }
    double temperature(double t,double latent) const {
        for(int j=0;j<16;++j) {
            const double change=(cost(t)-latent)/derivative(t);
            t-=change;
            if(fabs(change)<1.e-9) break;
        }
        return t;
    }
    double frostCost(double moved) const {
        const double n=(gas-moved)/gases[CO2].molar;
        const double all=moles-moved/gases[CO2].molar;
        const double p=all>0. ? gravity*(mass-moved)*n/all : 0.;
        return cost(dryPoint(p));
    }
    void bound(double dry) {
        amount=fmax(-dry,frostCost(0.)/latentCO2);
        search=amount>0. || (amount<0. && -amount<dry);
        if(amount>0.) amount=fmin(gas,amount);
    }
    void pack(Input& v) const {
        v.gas=float(gas); v.mass=float(mass); v.moles=float(moles); v.endpoint=float(amount);
        v.dt=float(dt); v.slope=float(slope); v.radiating=float(radiating); v.forcing=float(forcing);
        v.search=search;
    }
    bool higher(double m) const { return frostCost(m)>m*latentCO2; }
    double solve(uint32_t guess=none,bool* used=nullptr) const {
        if(used) *used=false;
        if(!search) return amount;
        double lo=fmin(amount,0.),hi=fmax(amount,0.);
        unsigned done=0;
        if(guess<bins) {
            // Reconstruct the proposed interval using exactly the reference
            // midpoints. The residual decreases with transferred mass: partial
            // pressure falls while latent heat increases. Certify both ends
            // before skipping any FP64 evaluations. Preserve the tie rule.
            double a=lo,b=hi;
            for(unsigned bit=bins>>1;bit;bit>>=1) {
                const double mid=.5*(a+b);
                if(guess&bit) a=mid; else b=mid;
            }
            if((guess==0 || higher(a)) && (guess==bins-1 || !higher(b))) {
                lo=a; hi=b; done=prefix;
                if(used) *used=true;
            }
        }
        for(unsigned j=done;j<iterations;++j) {
            const double m=.5*(lo+hi);
            if(higher(m)) lo=m; else hi=m;
        }
        return .5*(lo+hi);
    }
};
} // namespace mars::co2
