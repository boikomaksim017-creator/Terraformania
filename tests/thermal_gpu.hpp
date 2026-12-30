#pragma once
#include "../src/sim/step/co2.hpp"
#include "../src/sim/step/thermal_gpu.hpp"
#include "../src/sim/water/hydrology.hpp"
#include "../src/sim/soil/underground.hpp"
#include <cassert>
#include <cstdio>
#include <vector>

namespace mars::testco2 {
struct ThermalKernel : thermalgpu::Constants {
    using uint=uint32_t;
    using Input=thermalgpu::Input;
    using Result=thermalgpu::Result;
    using float4=thermalgpu::Quad;
    const Input* inputs;
    static float min(float a,float b) { return std::min(a,b); }
    static float max(float a,float b) { return std::max(a,b); }
    static float clamp(float a,float lo,float hi) { return std::clamp(a,lo,hi); }
    static float abs(float a) { return std::abs(a); }
    static float exp(float a) { return std::exp(a); }
    static float log(float a) { return std::log(a); }
    static float sqrt(float a) { return std::sqrt(a); }
#define CYCLE
#define EACH
#define ARG const Input&
#include "../src/compute/d3d11/thermal.hlsl"
#undef ARG
#undef EACH
#undef CYCLE
};
inline co2::Status scalarThermal(const thermalgpu::Input* in,thermalgpu::Result* out,unsigned n) noexcept {
    ThermalKernel kernel{thermalgpu::constants(n),in};
    for(unsigned i=0;i<n;++i) out[i]=kernel.thermalStep(i);
    return co2::Status::ready;
}

// Exercise a partial thread group, buried rocks, both mantles, and a
// separate glacier boundary above and below the water triple pressure.
inline void thermalCases(co2::Backend& backend) {
    constexpr unsigned n=67;
    std::vector<Column> cells(n);
    std::vector<thermalgpu::Input> inputs(n);
    std::vector<thermalgpu::Result> predicted(n),scalar(n);
    for(unsigned i=0;i<n;++i) {
        auto& c=cells[i];
        const bool sheet=i%5>=3;
        c.ground=sheet ? (i%5==3 ? 270. : 272.95) : 170.+i;
        c.stones.seed(c.ground+7.);
        for(int j=0;j<soil::beds;++j)
            c.strata.bed[j].kg[soil::Basalt]=(1100.+55.*j)*soil::width(j);
        c.strata.calibration=1.e-6;
        c.ice=i%5==2 ? .003 : 0.;
        c.dry=i%5==1 || i%5==2 ? .02*i : 0.;
        c.fraction=sheet ? .61 : 0.;
        c.bulk=sheet ? 40.+.1*i : 0.;
        c.liquid=sheet ? (i%5==3 ? .02 : .2) : 0.;
        c.frost.water.t.fill(c.ground);
        for(int j=0;j<layerCount;++j) {
            auto& l=c.layers[j];
            l.gas[CO2]=(i%5==3 ? 450. : 905.)/(gravity*layerCount);
            l.gas[Vapour]=.0002;
            l.temperature=c.ground-8.-(i%3==1 ? 6.*j : 0.);
        }
        if(!i) {
            // Dry adiabatic displacement with no ground contrast. FP32
            // may suggest convection at a face whose actual buoyancy is zero.
            c.strata.exposure=0.;
            c.layers[0].temperature=c.ground;
            for(int j=1;j<layerCount;++j)
                c.layers[j].temperature=c.layers[j-1].temperature*
                    vertical::adiabatic(Mixture(c.layers[j-1].gas),-sigmaGrid.logStep[j]);
        }
        c.collectAir();
        thermalgpu::pack(c,370.,sheet ? 6. : 725.,207.,inputs[i]);
        inputs[i].down=33.f;
    }
    co2::Times times;
    assert(backend.thermal(inputs.data(),predicted.data(),n,times)==co2::Status::ready);
    scalarThermal(inputs.data(),scalar.data(),n);
    for(unsigned i=0;i<n;++i) {
        auto a=cells[i],b=a;
        const auto& v=inputs[i];
        const auto& p=predicted[i];
        const auto& ref=scalar[i];
        assert(p.valid() && std::abs(p.glacier-ref.glacier)<.002 && std::abs(p.water-ref.water)<1.e-6);
        for(int j=0;j<soil::n;++j) assert(std::abs(p.soil[j]/ref.soil[j]-1.f)<1.e-5f);
        for(int j=0;j<18;++j) assert(std::abs(p.mantle[j]-ref.mantle[j])<1.e-5f);
        for(unsigned j=0;j<thermalgpu::bodies;++j) assert(std::abs(p.rocks[j]-ref.rocks[j])<.002);
        const auto medium=a.medium(207.);
        const double lower=.56*sqrt(v.pressure/610.);
        const auto outA=soil::stones(a,medium,v.shortwave,v.down,lower,v.dt);
        const auto outB=soil::stones(b,medium,v.shortwave,v.down,lower,v.dt,p.rocks);
        assert(std::abs(outA-outB)<1.e-9);
        for(unsigned j=0;j<thermalgpu::bodies;++j) {
            assert(std::abs(a.stones.items[j].skin-b.stones.items[j].skin)<1.e-9);
            assert(std::abs(a.stones.items[j].core-b.stones.items[j].core)<1.e-9);
        }
        const bool separate=v.patch>0.f;
        if(separate) {
            const double watts=v.iceLight+v.patch*ir::emissivity*v.down;
            hydro::glacier(a,v.patch,watts,lower,medium.heat[0],v.dt);
            hydro::glacier(b,v.patch,watts,lower,medium.heat[0],v.dt,p.glacier,p.mantle);
            assert(std::abs(a.glacierT-p.glacier)<.002 && std::abs(a.glacierT-b.glacierT)<1.e-9);
            assert(p.water<0.f);
        }
        const double contact=lower*(1.-v.share);
        const vertical::Transport exact(a.layers,v.dt,a.ground,contact);
        const vertical::Transport checked(b.layers,v.dt,b.ground,contact,p.flow);
        for(int j=1;j<layerCount;++j) {
            assert(std::abs(exact.flow[j]-checked.flow[j])<1.e-11*(1.+exact.flow[j]));
            if(i) assert(std::abs(p.flow[j-1]-exact.flow[j])<.002*(1.+exact.flow[j]));
        }
        if(separate) {
            hydro::surface(a,v.dt,medium.heat[0],true);
            hydro::surface(b,v.dt,medium.heat[0],true,p.water);
            assert(std::abs(a.gas[Vapour]-b.gas[Vapour])<1.e-11 && std::abs(a.poolT-b.poolT)<1.e-7);
            assert(std::abs(a.liquid-b.liquid)<1.e-10);
            assert(v.pressure<water::pt ? b.liquid==0. : b.liquid>0.);
            const double before=cells[i].sheetMass()+cells[i].liquid+cells[i].gas[Vapour];
            assert(std::abs(before-(b.ice+b.sheetMass()+b.liquid+b.gas[Vapour]))<1.e-10);
        }
        const soil::Step s(medium,a.subsurface,v.dt),t(medium,b.subsurface,v.dt,p.soil);
        const thermal::IceStep ia(a,s,v.dt,separate),ib(b,t,v.dt,separate,p.mantle);
        s.finish(a.subsurface,ia.finish(a,a.ground));
        t.finish(b.subsurface,ib.finish(b,b.ground));
        for(int j=0;j<soil::n;++j) assert(std::abs(a.subsurface.t[j]-b.subsurface.t[j])<1.e-9);
        for(int j=0;j<12;++j) assert(std::abs(a.frost.water.t[j]-b.frost.water.t[j])<1.e-7);
        for(int j=0;j<6;++j) assert(std::abs(a.frost.co2.t[j]-b.frost.co2.t[j])<1.e-9);
    }
    auto bad=predicted.front();
    bad.soil[1]=NAN;
    assert(!bad.valid() && soil::reciprocal(3.,bad.soil,1)==1./3.);
    bad.soil[1]=.9f;
    assert(soil::reciprocal(3.,bad.soil,1)==1./3.);
    // Near the triple point an evaporating film can change the admissible
    // phases. An interior seed may not change branch selection.
    auto crossing=[](double q) {
        const double p=water::pt-.01-gravity*q;
        return water::Pressure{p,p*(.1-q)/(1.-q)};
    };
    auto film=[&](double seed) {
        return water::contact(30000.,275.,.3,.5,269.,.1,.1,.00004,crossing,seed);
    };
    const auto reference=film(NAN),guarded=film(-.01);
    assert(reference.added==guarded.added && reference.liquid==guarded.liquid && reference.t==guarded.t);
    double flow=0.;
    assert(vertical::refineFlow(2.,0.,10.,1.,flow) && flow==2.);
    assert(vertical::refineFlow(3.,-.0001,10.,1.,flow) && std::abs(flow-3.)<1.e-14);
    assert(!vertical::refineFlow(4.,0.,10.,1.,flow));
    assert(!vertical::refineFlow(NAN,-.0001,10.,1.,flow));
    std::puts("Soil, rock, ice, vertical transport and pressure-dependent phase predictions: FP64 closure passed");
}
} // namespace mars::testco2
