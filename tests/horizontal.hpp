#pragma once
#include "../src/sim/step/co2.hpp"
#include "../src/sim/step/horizontal.hpp"
#include <cassert>
#include <cstdio>
#include <vector>

namespace mars::testco2 {
#ifndef _WIN32
// Scalar binding of exactly the source that D3DCompile consumes on Windows.
struct HorizontalKernel {
    using Input=horizontal::Input;
    using Result=horizontal::Result;
    using uint=uint32_t;
    const Input* inputs;
    static float exp(float v) { return std::exp(v); }
#define UNROLL_LAYERS
#include "../src/compute/d3d11/horizontal.hlsl"
#undef UNROLL_LAYERS
};
inline co2::Status dispatchHorizontal(const horizontal::Input* in,horizontal::Result* out,
                                      unsigned n,co2::Times&) noexcept {
    HorizontalKernel kernel{in};
    for(unsigned i=0;i<n;++i) out[i]=kernel.horizontalStep(i);
    return co2::Status::ready;
}
#endif

// Follow a tracer and the corresponding heat through the same horizontal
// reduction as Climate::advance. Unequal areas, differing gas mixtures and
// relief on both sides of the datum make a uniform-cell average incorrect.
template<class Device> inline void horizontalCases(Device& device) {
    constexpr unsigned n=67; // includes a partial thread group
    std::vector<Column> cells(n);
    std::vector<horizontal::Input> inputs(n);
    std::vector<horizontal::Result> results(n);
    double area[n],height[n],weights[n];
    for(unsigned i=0;i<n;++i) {
        area[i]=1.e9*(.1+double(i)/n);
        height[i]=(double(i)-16.)*420.;
        auto& c=cells[i];
        for(int j=0;j<layerCount;++j) {
            auto& l=c.layers[j];
            l.temperature=142.+1.23*i+4.8*j;
            l.gas[CO2]=12.+.2*i+j;
            l.gas[N2]=.04*(n-i);
            l.gas[Vapour]=.0001*(1+j);
            if(i==2 && j==3) l.gas[CH4]=.004;
            if(i%3==0) l.gas[H2]=2.;
        }
        c.collectAir();
    }
    double maxWeight=0.,maxCooling=0.;
    for(double dt:{600.,3600.,29400.}) {
        const double rate=-std::expm1(-dt/(2.5*solSeconds));
        for(unsigned i=0;i<n;++i)
            weights[i]=horizontal::pack(cells[i],height[i],rate,inputs[i]);
        co2::Times times;
        assert(device.horizontal(inputs.data(),results.data(),n,times)==co2::Status::ready);
        double total=0.,sent[layerCount]{},before[layerCount]{},tracer=0.;
        for(unsigned i=0;i<n;++i) {
            const auto& c=cells[i];
            const auto& r=results[i];
            assert(r.valid() && r.potential==inputs[i].potential);
            const double ref=std::exp(horizontal::exponent(c,height[i]));
            weights[i]=horizontal::weight(weights[i],&r);
            assert(std::abs(r.factor/ref-1.)<2.e-6);
            maxWeight=std::fmax(maxWeight,std::abs(weights[i]/ref-1.));
            total+=area[i]*weights[i];
            tracer+=area[i]*c.layers[3].gas[CH4];
            for(int j=0;j<layerCount;++j) {
                const auto& l=c.layers[j];
                const double amount=horizontal::exported(l,j,rate,&r);
                assert(std::abs(r.cooling[j]-l.temperature*rate)<2.e-5);
                maxCooling=std::fmax(maxCooling,std::abs(amount/l.capacity()-l.temperature*rate));
                before[j]+=area[i]*l.heat();
                sent[j]+=area[i]*amount;
            }
        }
        double after[layerCount]{},recovered=0.;
        for(unsigned i=0;i<n;++i) {
            const auto& c=cells[i];
            const auto& r=results[i];
            const double share=weights[i]/total;
            for(int j=0;j<layerCount;++j) {
                const auto& l=c.layers[j];
                const double retained=l.heat()-horizontal::exported(l,j,rate,&r);
                after[j]+=area[i]*(retained+share*sent[j]);
            }
            const double local=(1.-rate)*c.layers[3].gas[CH4]+share*(tracer*rate);
            assert(local>0. && (i!=2 || local<c.layers[3].gas[CH4]));
            recovered+=area[i]*local;
        }
        assert(std::abs(recovered/tracer-1.)<1.e-13);
        for(int j=0;j<layerCount;++j) assert(std::abs(after[j]/before[j]-1.)<1.e-13);

        auto bad=results[0];
        const auto& c=cells[0];
        bad.factor*=2.f;
        assert(horizontal::weight(c,height[0],&bad)==horizontal::weight(c,height[0],nullptr));
        bad=results[0]; bad.cooling[2]+=1.f;
        assert(horizontal::exported(c.layers[2],2,rate,&bad)==c.layers[2].heat()*rate);
        bad=results[0]; bad.inverse=NAN;
        assert(!bad.valid());
    }
    assert(maxWeight<1.e-6 && maxCooling<=2.e-5);
    std::printf("Horizontal tracer and heat conserved per level, max receiving weight error %.3g relative, cooling %.3g K\n",
                maxWeight,maxCooling);
}
} // namespace mars::testco2
