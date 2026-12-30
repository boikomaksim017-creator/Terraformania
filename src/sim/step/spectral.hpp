#pragma once
#ifndef __CUDACC_RTC__
#include "downward.hpp"
#endif

namespace mars::spectral {
// Transient copies only. The authoritative masses, enthalpy and time are
// still double in Column. One upload serves both directions of IR transfer.
// Do not transmit a second array of zeros for an atmosphere without
// H2, CH4, NH3, O3 or SO2. One nonzero sample restores all five species.
struct Trace { float gas[8][5]; };
struct Input {
    float dt,pressure,t[8],cap[8],gas[8][6]; // s, Pa, K, J/(m² K), kg/m²
};

// Fixed layout shared by the portable kernel and NVRTC. Use the optical
// depths derived from the same spectra.bin, including all six CIA pairs.
struct Tables {
    static constexpr int bins=113,rows=8*6*6*bins;
    float tau[rows][12];
    double cia[6][6][12],mid[8],inverseMolar[11],temps[6],pressures[6];
    double gasLaw,diffusivity,avogadro;
    int line[8],pairs[6][2];
};
static_assert(sizeof(Input)==264 && sizeof(Trace)==160 && sizeof(Tables)==Tables::rows*48+3808);

#ifndef __CUDACC_RTC__
static_assert(layerCount==8 && gasCount==11 && H2==6 && ir::knots==6 && ir::bands==12 &&
              ir::Tables::bins==Tables::bins);

inline bool pack(const Column& c,double dt,Input& v,Trace& trace) {
    bool active=false;
    v.dt=float(dt);
    v.pressure=float(Mixture(c.gas).pressure());
    for(int j=0;j<layerCount;++j) {
        const auto& l=c.layers[j];
        v.t[j]=float(l.temperature);
        v.cap[j]=float(l.capacity());
        for(int i=0;i<H2;++i) v.gas[j][i]=float(l.gas[i]);
        for(int i=H2;i<gasCount;++i) {
            trace.gas[j][i-H2]=float(l.gas[i]);
            active|=l.gas[i]!=0.;
        }
    }
    return active;
}

// One immutable copy per process, allocated outside the Win32 thread stack.
// The caller has already loaded PlanetData before requesting device tables.
inline const Tables& tables() {
    static Tables data;
    static const bool built=[] {
        const auto& grid=ir::tables();
        for(int i=0;i<Tables::rows;++i)
            for(int b=0;b<ir::bands;++b) data.tau[i][b]=grid.optical[i].tau[b];
        std::memcpy(data.cia,grid.cia,sizeof(data.cia));
        for(int i=0;i<layerCount;++i) data.mid[i]=sigmaGrid.mid[i];
        for(int i=0;i<gasCount;++i) data.inverseMolar[i]=1./gases[i].molar;
        for(int i=0;i<ir::knots;++i) {
            data.temps[i]=ir::temps[i];
            data.pressures[i]=ir::pressures[i];
        }
        data.gasLaw=gasConstant;
        data.diffusivity=ir::diffusivity;
        data.avogadro=ir::avogadro;
        for(int i=0;i<8;++i) data.line[i]=ir::lineGas[i];
        for(int i=0;i<6;++i) for(int j=0;j<2;++j) data.pairs[i][j]=ir::pairs[i][j];
        return true;
    }();
    (void)built;
    return data;
}
#endif
} // namespace mars::spectral
