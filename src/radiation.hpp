#pragma once
#include "air.hpp"
#include <vector>
#include <cstdio>
#include <cstring>

namespace mars::ir {
constexpr double sigma=5.670374419e-8, emissivity=.95;
constexpr int bands=12, points=16, knots=6;
constexpr double edges[]={0,250,450,550,620,690,760,900,1100,1250,1450,1800,2500};
constexpr double quantile[]={0,.05,.15,.25,.35,.45,.55,.65,.75,.83,.9,.95,.98,.995,.999,.9999,1};
constexpr double temps[]={120,170,220,270,330,420};
constexpr double pressures[]={1,20,200,2000,20000,200000};
constexpr Gas lineGas[]={CO2,Vapour,CO,CH4,NH3,O3,SO2,O2};
constexpr Gas pairs[][2]={{CO2,H2},{CO2,CH4},{CO2,CO2},{CO2,Argon},{N2,N2},{N2,H2}};
using Spectrum=std::array<double,bands>;
struct Raw {
    float k[8][knots][knots][bands][points]; // m²/kg, sorted within band
    double cia[6][knots][bands];             // m^5/molecule^2
};
static_assert(sizeof(Raw)==224640);
struct Axis { int index; double weight; };
inline Axis interval(const double* axis,double value) {
    int i=0;
    while(i<knots-2 && value>axis[i+1]) ++i;
    return {i,saturate((value-axis[i])/(axis[i+1]-axis[i]))};
}
inline double flux(double t) { return sigma*t*t*t*t; }

// Integrated Planck fractions in wavenumber space, normalised per K.
// The transparent short wavelength tail is retained in the energy balance.
constexpr int planckSize=601;
struct Tables {
    static constexpr int bins=113; // log2 mass from -36 to +20 in half octaves
    struct Row { float tau[bands]; };
    std::vector<Row> optical;
    double cia[6][knots][bands]{};
    Spectrum planck[planckSize]{};
    bool load() {
        if(!optical.empty()) return true;
        std::vector<Raw> input(1);
        Raw& raw=input[0];
#ifdef _WIN32
        auto res=FindResourceW(nullptr,MAKEINTRESOURCEW(104),MAKEINTRESOURCEW(10));
        if(!res || SizeofResource(nullptr,res)!=sizeof(Raw)) return false;
        const void* src=LockResource(LoadResource(nullptr,res));
        if(!src) return false;
        memcpy(&raw,src,sizeof(Raw));
#else
        auto f=std::fopen("src/spectra.bin","rb");
        if(!f) return false;
        bool ok=std::fread(&raw,sizeof(Raw),1,f)==1 && std::fgetc(f)==EOF;
        std::fclose(f);
        if(!ok) return false;
#endif
        memcpy(cia,raw.cia,sizeof(cia));
        optical.resize(8*knots*knots*bins);
        for(int i=0;i<8;++i) for(int t=0;t<knots;++t) for(int p=0;p<knots;++p) {
            for(int j=0;j<bins;++j) {
                double m=exp2(.5*j-36.);
                Row& r=optical[((i*knots+t)*knots+p)*bins+j];
                for(int b=0;b<bands;++b) {
                    const auto& k=raw.k[i][t][p][b];
                    // Factoring out the least opaque interval prevents
                    // underflow even for a saturated band.
                    double lost=0.;
                    for(int n=1;n<points;++n)
                        lost-=(quantile[n+1]-quantile[n])*expm1(-(k[n]-k[0])*m);
                    r.tau[b]=float(k[0]*m-log1p(-lost));
                }
            }
        }
        for(int t=1;t<planckSize;++t) for(int b=0;b<bands;++b) {
            double sum=0.;
            for(double nu=edges[b]+.5;nu<edges[b+1];nu+=1.) {
                const double x=1.438776877*nu/t;
                if(x<700.) sum+=x*x*x/expm1(x);
            }
            planck[t][b]=sum*(1.438776877/t)*15./pow(.5*tau,4.);
        }
        return true;
    }
    void addGas(Spectrum& depth,int i,Axis t,Axis p,double mass) const {
        if(mass<=0.) return;
        const double bin=2.*(log2(mass)+36.);
        const int j=int(clamp(bin,0.,bins-2));
        const double f=saturate(bin-j);
        // Outside the tabulated range use the end mass absorption coefficient.
        const double scale=bin<0. ? mass*0x1p36 : bin>bins-1 ? mass*0x1p-20 : 1.;
        const auto* r=&optical[((i*knots+t.index)*knots+p.index)*bins+j];
        for(int b=0;b<bands;++b) {
            auto mix=[&](int a) { return (1.-f)*r[a].tau[b]+f*r[a+1].tau[b]; };
            double low=(1.-p.weight)*mix(0)+p.weight*mix(bins);
            double high=(1.-p.weight)*mix(knots*bins)+p.weight*mix((knots+1)*bins);
            depth[b]+=scale*((1.-t.weight)*low+t.weight*high);
        }
    }
};
inline Tables tables;

// Random overlap of different molecular line lists in each band.
// Curtis-Godson equivalent path, mean pressure p_s/2 by column mass.
// CIA integrates n_i n_j dz for an exponential column, not mass alone.
struct Depth { Spectrum lines{},pairsOnly{}; };
inline Depth absorption(const Column& c,const Mixture& mix) {
    Depth out;
    Axis t=interval(temps,c.air),p=interval(pressures,.5*mix.pressure());
    constexpr double diffusivity=1.66, avogadro=6.02214076e23;
    for(int i=0;i<8;++i)
        tables.addGas(out.lines,i,t,p,diffusivity*c.gas[lineGas[i]]);
    const double height=gasConstant*c.air/(gravity*mix.molar());
    for(int i=0;i<6;++i) {
        const auto x=pairs[i][0],y=pairs[i][1];
        if(!c.gas[x] || !c.gas[y]) continue;
        double path=diffusivity*avogadro*avogadro*(c.gas[x]/gases[x].molar)
                   *(c.gas[y]/gases[y].molar)/(2.*height);
        for(int b=0;b<bands;++b)
            out.pairsOnly[b]+=path*((1.-t.weight)*tables.cia[i][t.index][b]+t.weight*tables.cia[i][t.index+1][b]);
    }
    return out;
}

struct Radiation {
    double down=0.,up=0.,absorbed=0.,space=0.,reflectedEscape=0.;
    double toGround() const { return emissivity*down; }
    double airLoss() const { return toGround()+up+reflectedEscape; }
};
inline Radiation transfer(const Column& c,const Mixture& mix) {
    const auto depth=absorption(c,mix);
    Spectrum trans,up{},down{};
    trans.fill(1.);
    double left=1.;
    for(int j=0;j<layerCount;++j) {
        const double z=boundaries[j];
        const double temperature=profileTemperature(c,mix,z);
        const double h=gasConstant*temperature/(gravity*mix.molar());
        const double next=j==layerCount-1 ? 0. : left*exp((z-boundaries[j+1])/h);
        const double mass=left-next, square=mass*(left+next);
        const int t=int(clamp(temperature,1.,planckSize-2.));
        const double frac=saturate(temperature-t);
        const double power=flux(temperature);
        for(int b=0;b<bands;++b) {
            const double x=mass*depth.lines[b]+square*depth.pairsOnly[b];
            const double pass=exp(-x);
            const double emitted=(1.-pass)*power*((1.-frac)*tables.planck[t][b]+frac*tables.planck[t+1][b]);
            down[b]+=trans[b]*emitted;
            up[b]=up[b]*pass+emitted;
            trans[b]*=pass;
        }
        left=next;
    }
    Radiation r;
    const int g=int(clamp(c.ground,1.,planckSize-2.));
    const double f=saturate(c.ground-g),outgoing=emissivity*flux(c.ground);
    for(int b=0;b<bands;++b) {
        r.down+=down[b];
        r.up+=up[b];
        r.reflectedEscape+=(1.-emissivity)*down[b]*trans[b];
        r.absorbed+=outgoing*(1.-trans[b])*((1.-f)*tables.planck[g][b]+f*tables.planck[g+1][b]);
    }
    r.space=outgoing-r.absorbed+r.up+r.reflectedEscape;
    return r;
}
// Ten-minute spectral update. Thermal fluxes change at every integrator
// step. Keep the ratios in the world so reloads preserve intermediate steps.
inline Radiation evaluate(Column& c,const Mixture& mix,bool update) {
    const double air=flux(c.air),ground=emissivity*flux(c.ground);
    if(update || (c.back==0. && c.absorb==0.)) {
        auto r=transfer(c,mix);
        c.absorb=r.absorbed/ground;
        c.back=r.down/air;
        c.out=(r.up+r.reflectedEscape)/air;
        return r;
    }
    Radiation r;
    r.absorbed=c.absorb*ground;
    r.down=c.back*air;
    r.up=c.out*air;
    r.space=ground-r.absorbed+r.up;
    return r;
}
} // namespace mars::ir
