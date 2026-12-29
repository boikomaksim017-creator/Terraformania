#pragma once
#include "radiation.hpp"
#include <cstdint>

namespace mars::co2 {
// A GPU proposes the first bits of the same binary search as the CPU.
// Only these integers cross back. Reservoirs and energy never leave FP64.
constexpr unsigned iterations=22, prefix=14;
constexpr uint32_t bins=1u<<prefix, none=UINT32_MAX;
struct Input {
    float gas,mass,moles,endpoint; // kg/m², kg/m², mol/m², signed kg/m²
    float dt,slope,radiating,forcing; // s, W/(m² K), emissivity, W/m²
};
static_assert(sizeof(Input)==32);
enum class Status { ready, unavailable, memory, shader, device, invalid };
struct Times {
    double upload=0.,wait=0.,read=0.,compute=-1.; // wall ms, GPU timestamp ms if supported
};
struct Backend {
    virtual ~Backend()=default;
    virtual Status dispatch(const Input* in,uint32_t* out,unsigned count,Times& times) noexcept=0;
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
    Input pack() const {
        return {float(gas),float(mass),float(moles),float(amount),float(dt),
                float(slope),float(radiating),float(forcing)};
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
