#pragma once
#include "../src/save.hpp"
#include <cassert>
#include <cstdio>
#ifdef _WIN32
#include "../src/co2_d3d.hpp"
#endif

namespace mars::testco2 {
using co2::Status;
#ifdef _WIN32
using Device=co2::DirectCompute;
#else
// Portable exercise of the batch boundary. CI on Windows runs actual cs_5_0.
struct Device final : co2::Backend {
    Status init(bool) { return Status::ready; }
    Status dispatch(const co2::Input* in,uint32_t* out,unsigned n,co2::Times&) noexcept override {
        for(unsigned i=0;i<n;++i) {
            const auto& c=in[i];
            co2::Equation eq{c.gas,c.mass,c.moles,c.dt,c.slope,c.radiating,c.forcing};
            double a=fmin(0.,c.endpoint),b=fmax(0.,c.endpoint);
            uint32_t path=0;
            for(unsigned k=0;k<co2::prefix;++k) {
                double m=.5*(a+b);
                path<<=1;
                if(eq.higher(m)) { path|=1; a=m; } else b=m;
            }
            out[i]=path;
        }
        return Status::ready;
    }
};
#endif
struct Fault final : co2::Backend {
    unsigned calls=0;
    Status failure=Status::device;
    Status dispatch(const co2::Input*,uint32_t* out,unsigned n,co2::Times&) noexcept override {
        ++calls;
        std::fill_n(out,n,0u);
        out[n/2]=co2::none;
        return failure==Status::invalid ? Status::ready : failure;
    }
};

inline void same(const World& a,const World& b) {
    assert(a.ticks==b.ticks && a.climate.sheet.h==b.climate.sheet.h);
    assert(a.climate.archive.recent.last()==b.climate.archive.recent.last());
    for(int i=0;i<cellCount;++i) {
        const auto& x=a.climate.cells[i]; const auto& y=b.climate.cells[i];
        assert(x.dry==y.dry && x.gas==y.gas && x.ground==y.ground && x.ice==y.ice &&
               x.frost.co2.t==y.frost.co2.t && x.frost.water.t==y.frost.water.t &&
               x.subsurface.t==y.subsurface.t && x.pending==y.pending && x.sunlight==y.sunlight);
        assert(x.meter.latent==y.meter.latent && x.meter.dryIn==y.meter.dryIn &&
               x.meter.dryOut==y.meter.dryOut && x.meter.seconds==y.meter.seconds);
        for(int j=0;j<layerCount;++j) {
            const auto& p=x.layers[j]; const auto& q=y.layers[j];
            assert(p.gas==q.gas && p.temperature==q.temperature && p.cloud==q.cloud);
        }
    }
}
inline void boundaryCases(Device& device) {
    // Includes non-multiple-of-64 dispatch, both directions, gas-poor,
    // high-pressure mixtures and a film that sublimes completely.
    std::vector<co2::Equation> equations;
    for(double dt:{6.,120.,3600.,29586.}) for(double gas:{.01,160.,2100.}) {
        for(double other:{1.,60.}) for(double delta:{-80.,-1.,1.,80.}) {
            co2::Equation q{gas,gas+other,gas/gases[CO2].molar+other/gases[N2].molar,
                            dt,5.,.95,0.};
            q.forcing=q.frostCost(0.)/dt+delta;
            q.bound(100.);
            assert(q.search && (q.amount<0.)==(delta>0.));
            equations.push_back(q);
            if(delta>0.) {
                q.bound(1.e-9);
                assert(!q.search && q.solve()==-1.e-9);
                q.bound(0.);
                assert(!q.search && q.solve()==0.);
            }
        }
    }
    std::vector<co2::Input> inputs;
    for(auto& q:equations) inputs.push_back(q.pack());
    std::vector<uint32_t> guesses(inputs.size(),co2::none);
    co2::Times times;
    assert(device.dispatch(inputs.data(),guesses.data(),unsigned(inputs.size()),times)==Status::ready);
    int accepted=0;
    for(unsigned i=0;i<inputs.size();++i) {
        const auto& q=equations[i];
        assert(guesses[i]<co2::bins);
        bool used=false;
        const double moved=q.solve(guesses[i],&used);
        accepted+=used;
        assert(moved==q.solve() && moved<=q.gas && moved>=-100.);
        assert(q.solve(guesses[i]^(co2::bins/2))==moved);
        assert(q.solve(co2::bins)==moved);
        assert((moved>0.)==(q.amount>0.));
        const double t=q.temperature(160.,moved*latentCO2);
        assert(fabs(q.cost(t)-moved*latentCO2)<1.e-4);
    }
    assert(accepted>0);
    std::printf("CO2: %d/%zu certified intervals in boundary test\n",accepted,inputs.size());
}

inline void check() {
    Device device;
    assert(device.init(true)==Status::ready);
    boundaryCases(device);
    Climate::Hybrid batch(device);
    Save cpu,hybrid;
    // Keep an incomplete staggered window in both directions across a save.
    const auto file=std::filesystem::temp_directory_path()/("mars-co2-"+
        std::to_string(std::chrono::steady_clock::now().time_since_epoch().count())+".mars");
    cpu.world.integrate(7);
    assert(storage::write(file,cpu) && storage::read(file,hybrid));
    for(unsigned n:{1u,10u,60u,600u,1u}) {
        cpu.world.integrate(n);
        hybrid.world.integrate(n,false,&batch);
        same(cpu.world,hybrid.world);
        assert(batch.status==Status::ready);
    }
    assert(batch.batches>0);
    assert(hybrid.world.co2Active==batch.active && hybrid.world.co2Accepted==batch.accepted);
    // Load into a previously used world. Device diagnostics must not follow a save.
    cpu.world.co2Active=cpu.world.co2Accepted=1;
    assert(storage::write(file,hybrid) && storage::read(file,cpu));
    assert(cpu.world.co2Active==0 && cpu.world.co2Accepted==0);
    assert(std::filesystem::remove(file));
    const auto sixSols=uint64_t(6*solSeconds/6.);
    for(int k=0;k<3;++k) {
        cpu.world.integratePart(sixSols,true);
        hybrid.world.integratePart(sixSols,true,&batch);
        same(cpu.world,hybrid.world);
        assert(batch.status==Status::ready && batch.accepted>0);
    }
    {
        Simulation sim(&batch);
        auto paused=cpu.world;
        paused.paused=true;
        sim.restore(paused);
        auto pending=paused;
        sim.jumpPart(pending,sixSols);
        assert(pending.co2Accepted>0 && pending.co2Active==batch.active);
        // A cancelled jump must not leak its counters to the visible world.
        assert(sim.sample(0.).active==0);
        sim.restore(pending);
        const auto committed=sim.sample(0.);
        assert(committed.active==pending.co2Active && committed.accepted==pending.co2Accepted);
        sim.restore(paused);
        assert(sim.sample(0.).active==0 && sim.sample(0.).accepted==0);
    }
    const auto beforeFailure=cpu.world;
    cpu.world.integrate(600);
    for(auto error:{Status::device,Status::invalid,Status::memory,Status::unavailable}) {
        Fault fault;
        fault.failure=error;
        Climate::Hybrid failed(fault,error==Status::unavailable ? error : Status::ready);
        auto retry=beforeFailure;
        retry.integrate(600,false,&failed);
        same(cpu.world,retry);
        assert(!failed.work && failed.status==error);
        retry.integrate(1,false,&failed);
        assert(fault.calls==(error==Status::unavailable ? 0u : 1u));
    }
    std::puts("CO2: CPU/hybrid, short steps, calendar, save exchange and failover passed.");
}
} // namespace mars::testco2
