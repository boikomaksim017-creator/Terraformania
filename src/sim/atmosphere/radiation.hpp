#pragma once
#include "air.hpp"
#include "cloud_table.hpp"
#include <vector>
#include <cstdio>
#include <cstring>
#include <cstdint>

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
    void derive(const Raw& raw) {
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
    }
    struct MassBin { int j; double f,scale; };
    static MassBin massBin(double mass) {
        const double bin=2.*(log2(mass)+36.);
        const int j=int(clamp(bin,0.,bins-2));
        const double f=saturate(bin-j);
        // Outside the tabulated range use the end mass absorption coefficient.
        const double scale=bin<0. ? mass*0x1p36 : bin>bins-1 ? mass*0x1p-20 : 1.;
        return {j,f,scale};
    }
    void addGas(Spectrum& depth,int i,Axis t,Axis p,double mass) const {
        if(mass<=0.) return;
        const auto bin=massBin(mass);
        const auto f=bin.f,scale=bin.scale;
        const int j=bin.j;
        const auto* r=&optical[((i*knots+t.index)*knots+p.index)*bins+j];
        for(int b=0;b<bands;++b) {
            auto mix=[&](int a) { return (1.-f)*r[a].tau[b]+f*r[a+1].tau[b]; };
            double low=(1.-p.weight)*mix(0)+p.weight*mix(bins);
            double high=(1.-p.weight)*mix(knots*bins)+p.weight*mix((knots+1)*bins);
            depth[b]+=scale*((1.-t.weight)*low+t.weight*high);
        }
    }
};
const Tables& tables();

// Random overlap, with one equivalent path per species. Using the full
// absorber path once avoids counting the same saturated line eight times.
using Slabs=std::array<Spectrum,layerCount>;
constexpr double diffusivity=1.66, avogadro=6.02214076e23;
struct Path {
    Axis temperature,pressure;
    double weights[layerCount];
};
inline Path absorber(const Column& c,const Mixture& mix,Gas id) {
    double temperature=0.,pressure=0.;
    Path path;
    for(int j=0;j<layerCount;++j) {
        const double w=path.weights[j]=c.layers[j].gas[id]/c.gas[id];
        temperature+=w*c.layers[j].temperature;
        pressure+=w*sigmaGrid.mid[j];
    }
    path.temperature=interval(temps,temperature);
    path.pressure=interval(pressures,pressure*mix.pressure());
    return path;
}
// Collision opacity: column molecules of x times local number
// density of y, integrated at the mass midpoint of each slab.
inline double densityFactor(const Stratum& l,const Mixture& mix,int j) {
    return diffusivity*avogadro*avogadro*mix.pressure()*sigmaGrid.mid[j]/
           (gasConstant*l.temperature*Mixture(l.gas).moles);
}
inline double collisionPath(const Stratum& l,double factor,int i) {
    const Gas x=pairs[i][0],y=pairs[i][1];
    if(!l.gas[x] || !l.gas[y]) return 0.;
    return factor*(l.gas[x]/gases[x].molar)*(l.gas[y]/gases[y].molar);
}
inline Slabs absorption(const Column& c,const Mixture& mix) {
    Slabs depth{};
    const auto& data=tables();
    for(int i=0;i<8;++i) {
        const Gas id=lineGas[i];
        if(!c.gas[id]) continue;
        const auto path=absorber(c,mix,id);
        Spectrum line{};
        data.addGas(line,i,path.temperature,path.pressure,diffusivity*c.gas[id]);
        for(int j=0;j<layerCount;++j)
            for(int b=0;b<bands;++b) depth[j][b]+=path.weights[j]*line[b];
    }
    for(int j=0;j<layerCount;++j) {
        const auto& l=c.layers[j];
        const auto t=interval(temps,l.temperature);
        const double factor=densityFactor(l,mix,j);
        for(int i=0;i<6;++i) {
            const double path=collisionPath(l,factor,i);
            if(!path) continue;
            const auto& k=data.cia[i];
            for(int b=0;b<bands;++b)
                depth[j][b]+=path*((1.-t.weight)*k[t.index][b]+t.weight*k[t.index+1][b]);
        }
    }
    return depth;
}

// The device interpolates line and collision tables, then distributes
// the optical depth over the layers. All divisions, logarithms and
// molecular paths use the same host FP64 expressions as absorption().
struct OpticalInput {
    double value[152]; // 8 × (4 coefficients + 8 weights), 8 × (T + 6 paths)
    uint32_t row[16];  // offsets in the shared lookup table, in spectra
};
static_assert(sizeof(OpticalInput)==1280 && sizeof(Slabs)==768);
constexpr unsigned lineRows=8*knots*knots*Tables::bins;
constexpr unsigned tableRows=lineRows+6*knots;
inline void opticalTable(Spectrum* rows) {
    const auto& data=tables();
    for(unsigned i=0;i<lineRows;++i)
        for(int b=0;b<bands;++b) rows[i][b]=data.optical[i].tau[b];
    for(int i=0;i<6;++i)
        for(int t=0;t<knots;++t)
            for(int b=0;b<bands;++b) rows[lineRows+i*knots+t][b]=data.cia[i][t][b];
}
inline void packOptics(const Column& c,OpticalInput& dst) {
    const Mixture mix(c.gas);
    for(int i=0;i<8;++i) {
        const Gas id=lineGas[i];
        auto* v=dst.value+12*i;
        if(!c.gas[id]) {
            dst.row[i]=0;
            for(int k=0;k<12;++k) v[k]=0.;
            continue;
        }
        const auto path=absorber(c,mix,id);
        const auto bin=Tables::massBin(diffusivity*c.gas[id]);
        dst.row[i]=((i*knots+path.temperature.index)*knots+path.pressure.index)*Tables::bins+bin.j;
        v[0]=bin.f; v[1]=path.pressure.weight; v[2]=path.temperature.weight; v[3]=bin.scale;
        for(int j=0;j<layerCount;++j) v[4+j]=path.weights[j];
    }
    for(int j=0;j<layerCount;++j) {
        auto* v=dst.value+96+7*j;
        const auto& l=c.layers[j];
        const auto t=interval(temps,l.temperature);
        const double factor=densityFactor(l,mix,j);
        dst.row[8+j]=lineRows+t.index;
        v[0]=t.weight;
        for(int i=0;i<6;++i) v[1+i]=collisionPath(l,factor,i);
    }
}

inline Spectrum fractions(double temp) {
    const int index=int(clamp(temp,1.,planckSize-2.));
    const double ratio=saturate(temp-index);
    Spectrum f;
    const auto* rows=tables().planck+index;
    for(int b=0;b<bands;++b)
        f[b]=(1.-ratio)*rows[0][b]+ratio*rows[1][b];
    return f;
}

// Each sweep deposits exactly the incoming minus outgoing energy in
// each volume. Linearise emission at fixed Planck weights for long steps.
// dt=0 evaluates simultaneous fluxes for diagnostics without changing state.
struct Radiation {
    Slabs gasAbsorb,absorptance;
    std::array<double,layerCount> cloudIce{},cloudDrops{};
    double down=0.,space=0.;
    std::array<double,layerCount> heating{};
    double toGround() const { return emissivity*down; }
    Radiation(const Column& c,const Mixture& mix,const Slabs* precomputed=nullptr)
        :gasAbsorb(precomputed ? *precomputed : absorption(c,mix)) {
        for(int j=0;j<layerCount;++j) {
            const auto& l=c.layers[j];
            cloudIce[j]=l.cloud-l.drops;
            cloudDrops[j]=l.drops;
            for(int b=0;b<bands;++b) {
                const double gas=gasAbsorb[j][b]=1.-exp(-gasAbsorb[j][b]);
                const double depth=cloudIce[j]*iceOpacity[b]+cloudDrops[j]*dropOpacity[b];
                absorptance[j][b]=depth>0. ? gas-(1.-gas)*expm1(-depth) : gas;
            }
        }
    }
    bool pass(const Stratum& l,int j,double dt,double solar=0.,const float* prediction=nullptr) {
        const double t=l.temperature;
        const auto f=fractions(t);
        const auto& a=absorptance[j];
        double receive=0.,emit=0.;
        for(int b=0;b<bands;++b) {
            receive+=a[b]*beam[b];
            emit+=a[b]*f[b];
        }
        const double power=flux(t);
        emit*=power;
        const double response=dt ? 4.*dt/(t*l.capacity()) : 0.;
        // The same temperature increment supplies shortwave heating
        // and the change in thermal emission, even in a thin high cloud.
        // The beam at the lower interface already includes the FP64
        // corrections to all earlier layers. Solve the local linear
        // balance for the remaining defect of the FP32 prediction.
        const double rhs=solar+receive-emit;
        const double d=1.+response*emit;
        double net;
        bool valid=true;
        if(prediction) {
            const double trial=prediction[j];
            // Correct the predicted heat budget before dividing. A
            // different last bit in the committed flux can change
            // transport at a phase boundary thousands of steps later.
            const double budget=d*trial;
            const double defect=rhs-budget;
            valid=fabs(defect)<=.001*d; // W/m² per layer
            const double corrected=budget+defect;
            net=(valid && corrected==rhs ? corrected : rhs)/d;
        } else net=rhs/d;
        const double source=power*(1.+response*net);
        for(int b=0;b<bands;++b) beam[b]+=a[b]*(source*f[b]-beam[b]);
        heating[j]+=net-solar;
        return valid;
    }
    Spectrum beam{};
    void downward(const Column& c,double dt,const std::array<double,layerCount>* sw=nullptr) {
        for(int j=layerCount-1;j>=0;--j) pass(c.layers[j],j,dt,sw ? (*sw)[j] : 0.);
        for(double v:beam) down+=v;
    }
    bool upward(const Column& c,double outgoing,double dt,const float* prediction=nullptr) {
        const auto f=fractions(c.ground);
        double tail=1.;
        for(int b=0;b<bands;++b) {
            beam[b]=(1.-emissivity)*beam[b]+outgoing*f[b];
            tail-=f[b];
        }
        for(int j=0;j<layerCount;++j)
            if(!pass(c.layers[j],j,dt,0.,prediction)) prediction=nullptr;
        space=tail*outgoing;
        for(double v:beam) space+=v;
        return prediction!=nullptr;
    }
};
inline Radiation transfer(const Column& c,const Mixture& mix) {
    Radiation r(c,mix);
    r.downward(c,0.);
    r.upward(c,emissivity*flux(c.ground),0.);
    return r;
}
} // namespace mars::ir
