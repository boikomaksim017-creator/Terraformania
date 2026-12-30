#pragma once
#include "../src/compute/cuda/kernels.cu"
#include "../src/sim/step/climate.hpp"
#include <cassert>
#include <cstdio>

namespace mars::testco2 {
inline void spectralCases() {
    double maxOpacity=0.,maxFlux=0.;
    int cases=0;
    float planck[ir::planckSize*ir::bands];
    for(int j=0;j<ir::planckSize*ir::bands;++j)
        planck[j]=float(ir::tables().planck[j/ir::bands][j%ir::bands]);
    const auto k=down::constants(1);
    auto check=[&](const Column& c,double dt) {
        spectral::Input in;
        down::Input layer;
        spectral::Trace trace;
        const bool extra=spectral::pack(c,dt,in,trace);
        down::Result result;
        cuda::mars_down(0,&in,extra ? &trace : nullptr,&layer,&result,&spectral::tables(),planck,&k,1);
        assert(layer.dt==float(dt));
        ir::Radiation reference(c,Mixture(c.gas));
        auto computed=reference;
        for(int j=0;j<layerCount;++j) {
            assert(layer.t[j]==float(c.layers[j].temperature) && layer.cap[j]==float(c.layers[j].capacity()));
            for(int b=0;b<ir::bands;++b) {
                const float a=layer.absorb[j*ir::bands+b];
                assert(a>=0.f && a<=1.f);
                maxOpacity=fmax(maxOpacity,fabs(a-reference.absorptance[j][b]));
            }
        }
        reference.downward(c,dt);
        assert(down::accept(c,dt,result,computed));
        for(int b=0;b<ir::bands;++b)
            maxFlux=fmax(maxFlux,fabs(computed.beam[b]-reference.beam[b]));
        maxFlux=fmax(maxFlux,fabs(computed.down-reference.down));
        for(int j=0;j<layerCount;++j)
            maxFlux=fmax(maxFlux,fabs(computed.heating[j]-reference.heating[j]));
        ++cases;
    };
    Climate climate;
    for(int i=0;i<cellCount;i+=53) check(climate.cells[i],i%2 ? 120. : 3600.);
    // Include all line species, sub-table traces and collision pairs in
    // individual, nonisothermal profiles across the pressure grid.
    for(double mass:{.01,160.,16000.,72000.}) for(int kind=0;kind<=6;++kind) {
        Column c;
        for(int j=0;j<layerCount;++j) {
            auto& l=c.layers[j];
            l.temperature=450.-50.*j;
            const double m=mass*sigmaGrid.part[j];
            if(kind<6) {
                l.gas[ir::pairs[kind][0]]+=.6*m;
                l.gas[ir::pairs[kind][1]]+=.4*m;
            } else {
                for(int i=0;i<gasCount;++i) l.gas[i]=m*(i+j+1)/120.;
                l.gas[O3]=1.e-14*sigmaGrid.part[j];
            }
        }
        c.collectAir();
        check(c,3600.);
    }
    std::printf("CUDA absorption and downward IR (host): %d columns, max absorptance %.4g, flux %.4g W/m2\n",
                cases,maxOpacity,maxFlux);
    assert(maxOpacity<1.e-6 && maxFlux<.001);
}
} // namespace mars::testco2
