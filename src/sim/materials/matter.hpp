#pragma once
#include "../soil/soil.hpp"

namespace mars::thermal {
// SI. A material may be shared by arbitrarily many bodies. A footprint is
// the projected area allocated to the body by the incident radiation budget.
struct Material {
    double rho,cp,k,albedo,emissivity;
};
struct Geometry {
    double volume,footprint,exposed,contact,depth;
};
struct State {
    double skin=210.,core=210.;
    bool valid() const { return skin>0. && core>0. && std::isfinite(skin+core); }
};
// Quartic radiation balance for a finite surface. Test a proposed
// temperature against the actual, possibly changed, neighbouring bodies.
// Accept only a small Newton correction. Finish to the CPU tolerance.
inline double radiativeRoot(double slope,double rhs,double coeff,double t,int iterations,double predicted) {
    if(predicted>0. && predicted<2000.) {
        const double b=coeff*predicted*predicted*predicted;
        const double d=((slope+b)*predicted-rhs)/(slope+4.*b);
        if(std::abs(d)<.1) {
            t=predicted-d;
            if(std::abs(d)<1.e-9) return t;
        }
    }
    for(int i=0;i<iterations;++i) {
        const double b=coeff*t*t*t;
        const double stepK=((slope+b)*t-rhs)/(slope+4.*b);
        t-=stepK;
        if(fabs(stepK)<1.e-9) break;
    }
    return t;
}
struct Body {
    Material material;
    Geometry shape;
    double mass() const { return material.rho*shape.volume; }
    double heatCapacity() const { return mass()*material.cp; }
    double energy(State s) const { return heatCapacity()*(.25*s.skin+.75*s.core); }
    // A one-quarter mass outer shell, a three-quarter mass core.
    // Replace both with more volume elements for a finely resolved object.
    soil::Reservoir skin(State& s,double count=1.) const { return {s.skin,.25*count*heatCapacity()}; }
    double resistance() const { return .5*shape.depth/material.k; }
    double conductance(const Body& other,double patch) const {
        return patch/(resistance()+other.resistance());
    }
    double touch(State& a,const Body& other,State& b,double patch,double dt,
                 double countA=1.,double countB=1.) const {
        return skin(a,countA).exchange(other.skin(b,countB),conductance(other,patch),dt);
    }
    // Backward Euler with the core and both finite neighbours eliminated.
    // Inputs in W per projected m². Return emitted W summed over the bodies.
    double advance(State& s,double count,soil::Reservoir bed,soil::Reservoir air,
                   double groundK,double convection,double solar,double longwave,
                   double dt,double sky=1.,double coreJoules=0.,double predicted=0.) const {
        const double a=count*shape.footprint,cap=count*heatCapacity();
        const double outer=.25*cap,inner=.75*cap;
        s.core+=coreJoules/inner; // work deposited inside each body, J per body
        const double deep=soil::Reservoir{s.core,inner}.reduced(a/resistance(),dt);
        const double rock=bed.reduced(groundK*count*shape.contact,dt);
        const double gas=air.reduced(convection*count*shape.exposed,dt);
        const double slope=outer/dt+rock+gas+deep;
        const double rhs=outer/dt*s.skin+rock*bed.t+gas*air.t+deep*s.core+
                         a*((1.-material.albedo)*solar+material.emissivity*longwave);
        const double coeff=sky*a*material.emissivity*5.670374419e-8;
        const double t=radiativeRoot(slope,rhs,coeff,s.skin,12,predicted);
        bed.t+=dt*rock*(t-bed.t)/bed.capacity;
        air.t+=dt*gas*(t-air.t)/air.capacity;
        s.core+=dt*deep*(t-s.core)/inner;
        s.skin=t;
        return coeff*t*t*t*t;
    }
};

// Types are in the same order as RockType. The last two are effective
// mixtures. Shape is an ellipsoid with a material-dependent transverse axis.
constexpr int types=4,sizes=5;
constexpr Material stone[]={{3050.,720.,2.15,.16,.95},{2700.,790.,1.45,.29,.95},
                            {2550.,760.,.93,.21,.95},{2840.,750.,1.83,.24,.95}};
constexpr double aspect[]={.49,.21,.55,.36},breadth[]={.72,.87,.64,.92},foot[]={.32,.56,.27,.15};
constexpr double diameter[]={.002,.01,.05,.25,1.25};
constexpr double share[]={.13,.23,.29,.24,.11};
constexpr Body fragment(int type,double width,double height) {
    const double area=.7853981633974483*breadth[type]*width*width;
    return {stone[type],{area*height*(2./3.),area,area*(1.+height/width),area*foot[type],height}};
}
constexpr auto catalogue=[] {
    std::array<Body,types*sizes> tab{};
    for(int k=0;k<types;++k) for(int j=0;j<sizes;++j)
        tab[k*sizes+j]=fragment(k,diameter[j],diameter[j]*aspect[k]);
    return tab;
}();
using Weights=std::array<double,types>;
constexpr Weights debris={.48,.06,.36,.10};
struct Outgoing {
    double area=0.,absorptance=0.;
    Outgoing(const Weights& fractions,double f,double cover) {
        for(int k=0;k<types;++k) {
            double ratio=1.;
            if(cover>0.) {
                ratio=0.;
                for(int j=0;j<sizes;++j)
                    ratio+=share[j]*std::max(0.,1.-cover/catalogue[k*sizes+j].shape.depth);
            }
            const double a=f*fractions[k]*ratio;
            area+=a;
            absorptance+=a*(1.-stone[k].albedo);
        }
    }
};
struct Bank {
    std::array<State,types*sizes> items{};
    void seed(double t) { items.fill({t,t}); }
    bool valid() const { for(auto s:items) if(!s.valid()) return false; return true; }
    State sample(int type,double height) const {
        // Equivalent thickness V/A rather than bounding-box width.
        const double d=height/aspect[type];
        int i=0;
        while(i<sizes-2 && d>diameter[i+1]) ++i;
        const auto& a=items[type*sizes+i]; const auto& b=items[type*sizes+i+1];
        const double f=std::clamp((d-diameter[i])/(diameter[i+1]-diameter[i]),0.,1.);
        return {a.skin+f*(b.skin-a.skin),a.core+f*(b.core-a.core)};
    }
    double energy(double area,const Weights& fractions) const {
        double sum=0.;
        for(int i=0;i<types*sizes;++i)
            sum+=area*fractions[i/sizes]*share[i%sizes]*catalogue[i].energy(items[i])/catalogue[i].shape.footprint;
        return sum;
    }
    double advance(double area,const Weights& fractions,soil::Reservoir bed,soil::Reservoir air,
                   double substrate,double h,double solar,double infrared,double dt,
                   double sky=1.,double cover=0.,const float* predicted=nullptr) {
        if(area<=0.) return 0.;
        double emitted=0.;
        for(int k=0;k<types;++k) {
            double prior=0.;
            for(int j=0;j<sizes;++j) {
                const int i=k*sizes+j;
                Body b=catalogue[i];
                const double patch=area*fractions[k]*share[j];
                if(patch<=0.) continue;
                const double n=patch/b.shape.footprint;
                // The fraction obscured by a blanket intercepts the light in
                // the blanket. Buried blocks remain in contact with it.
                const double exposed=std::max(0.,1.-cover/b.shape.depth);
                if(!sky) b.material.albedo=0.;
                const double kBed=1./(b.resistance()+.5*b.shape.depth/substrate);
                emitted+=b.advance(items[i],n,bed,air,kBed,h*exposed,solar*exposed,infrared*exposed,dt,sky*exposed,
                                   0.,predicted ? predicted[i] : 0.);
                if(prior>0.) {
                    const auto& other=catalogue[i-1];
                    const double contact=.018*std::min(patch,prior*other.shape.footprint);
                    b.touch(items[i],other,items[i-1],contact,dt,n,prior);
                }
                prior=n;
            }
        }
        return emitted;
    }
};

// Ice is carried in finite mass elements from top to bottom. Interfaces
// crowd near the surface and extend all the way to the base at any depth.
template<int N> struct Layer {
    std::array<double,N> t{};
    Layer() { t.fill(200.); }
    static double edge(int j,double h) {
        if(j==0 || j==N) return j==0 ? 0. : h;
        const double z=.002*double(1u<<(2*(j-1)));
        return h*z/(h+z*N/j);
    }
    bool valid() const { for(double x:t) if(!(x>0. && std::isfinite(x))) return false; return true; }
    double mean(double h) const {
        if(!h) return t[0];
        double result=0.,last=0.;
        for(int j=0;j<N;++j) {
            const double next=edge(j+1,h);
            result+=(next-last)*t[j]; last=next;
        }
        return result/h;
    }
    // Top addition or removal. Remap enthalpy by overlap of old and new
    // parcels, transporting their sensible heat. Return removed K m.
    double resize(double oldH,double h,double donor) {
        if(h==oldH) return 0.;
        if(!oldH) { t.fill(donor); return 0.; }
        const double shift=h-oldH;
        auto old=t;
        int i=0;
        double pos=shift,end=pos+edge(1,oldH),removed=0.;
        auto consume=[&](double stop) {
            double heat=0.;
            while(pos<stop && i<N) {
                const double next=std::min(stop,end);
                heat+=old[i]*(next-pos);
                pos=next;
                if(pos>=end && ++i<N) end=i==N-1?h:shift+edge(i+1,oldH);
            }
            return heat;
        };
        if(shift<0.) removed=consume(0.);
        if(!h) { t.fill(donor); return removed; }
        double top=0.;
        for(int j=0;j<N;++j) {
            const double bottom=edge(j+1,h);
            const double added=std::max(0.,std::min(bottom,shift)-top);
            const double width=bottom-top;
            const double q=consume(bottom)+added*donor;
            t[j]=width>0. && q>0. ? q/width : (j?t[j-1]:donor);
            top=bottom;
        }
        return removed;
    }
};
using Dry=Layer<6>;
using Wet=Layer<12>;
struct Frost {
    Dry co2;
    Wet water;
    bool valid() const { return co2.valid() && water.valid(); }
};
struct Ledger {
    double seconds=0.,solar=0.,reflected=0.,outgoing=0.,occulted=0.,latent=0.;
    double deposit=0.,sublime=0.,dryIn=0.,dryOut=0.,escape=0.;
};
} // namespace mars::thermal
