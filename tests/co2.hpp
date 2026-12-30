#pragma once
#include "../src/storage/save.hpp"
#include "../src/runtime/session.hpp"
#include "horizontal.hpp"
#include "thermal_gpu.hpp"
#include <cassert>
#include <cstdio>
#include <string>
#ifdef _WIN32
#include "../src/compute/d3d11/co2_d3d.hpp"
#endif

namespace mars::testco2 {
using co2::Status;
#ifdef _WIN32
using Device=co2::DirectCompute;
#else
// Run the actual scalar kernel with a host binding on non-Windows builds.
// Windows must compile and execute cs_5_0 on WARP.
struct DownKernel : down::Constants {
    using uint=uint32_t;
    using Input=down::Input;
    using Result=down::Result;
    const Input* inputs;
    static float clamp(float a,float lo,float hi) { return std::clamp(a,lo,hi); }
    static float weight(uint j) { return float(ir::tables().planck[j/ir::bands][j%ir::bands]); }
#define EACH
#include "../src/compute/d3d11/downward.hlsl"
#undef EACH
};
struct Device final : co2::Backend,co2::Constants {
    using uint=uint32_t;
    using Input=co2::Input;
    using Result=co2::Result;
    const Input* inputs=nullptr;
    static float min(float a,float b) { return std::min(a,b); }
    static float max(float a,float b) { return std::max(a,b); }
    static float clamp(float a,float lo,float hi) { return std::clamp(a,lo,hi); }
    static float abs(float a) { return std::abs(a); }
    static float exp(float a) { return std::exp(a); }
    static float log(float a) { return std::log(a); }
    static float weight(uint j) { return float(ir::tables().planck[j/ir::bands][j%ir::bands]); }
#define CYCLE
#define EACH
#define ARG const Input&
#include "../src/compute/d3d11/column.hlsl"
#undef ARG
#undef EACH
#undef CYCLE
    Status init(bool) { return Status::ready; }
    bool pipeline() const noexcept override { return true; }
    Status beginDown(const down::Input* in,down::Result* out,unsigned n,co2::Times&) noexcept override {
        DownKernel k{down::constants(n),in};
        for(unsigned j=0;j<n;++j) out[j]=k.downwardStep(j);
        return Status::ready;
    }
    Status horizontal(const horizontal::Input* in,horizontal::Result* out,unsigned n,co2::Times& t) noexcept override {
        return dispatchHorizontal(in,out,n,t);
    }
    Status thermal(const thermalgpu::Input* in,thermalgpu::Result* out,unsigned n,co2::Times&) noexcept override {
        return scalarThermal(in,out,n);
    }
    Status dispatch(const Input* in,Result* out,unsigned n,co2::Times&) noexcept override {
        static_cast<co2::Constants&>(*this)=co2::constants(n);
        inputs=in;
        for(unsigned i=0;i<n;++i) out[i]=columnStep(i);
        return Status::ready;
    }
};
#endif
struct Fault final : co2::Backend {
    unsigned calls=0;
    Status failure=Status::device;
    Status dispatch(const co2::Input*,co2::Result* out,unsigned n,co2::Times&) noexcept override {
        ++calls;
        std::fill_n(out,n,co2::Result{});
        out[n/2].interval=co2::none;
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
// Accepted FP32 spectral heating can change the last digits of an FP64
// reservoir. Compare physical fields explicitly. Fault recovery above must
// still be identical to CPU, including the partially accumulated window.
inline void compareColumns(const World& a,const World& b,bool single=false) {
    assert(a.ticks==b.ticks);
    for(int i=0;i<cellCount;++i) {
        const auto& x=a.climate.cells[i]; const auto& y=b.climate.cells[i];
        assert(x.pending==y.pending && x.sunlight==y.sunlight && x.meter.seconds==y.meter.seconds);
        assert(fabs(x.ground-y.ground)<.001 && fabs(x.minGround-y.minGround)<.001 &&
               fabs(x.maxGround-y.maxGround)<.001 && fabs(x.minAir-y.minAir)<.002 &&
               fabs(x.maxAir-y.maxAir)<.002);
        assert(fabs(x.ice-y.ice)<1.e-6 && fabs(x.bound-y.bound)<1.e-6 &&
               fabs(x.sheetMass()-y.sheetMass())<1.e-5 && fabs(x.dry-y.dry)<1.e-5);
        if(single) assert(x.dry==y.dry);
        for(int j=0;j<gasCount;++j) assert(fabs(x.gas[j]-y.gas[j])<1.e-5);
        for(int j=0;j<layerCount;++j) {
            const auto& u=x.layers[j]; const auto& v=y.layers[j];
            assert(fabs(u.temperature-v.temperature)<.002 && fabs(u.cloud-v.cloud)<1.e-6);
            for(int k=0;k<gasCount;++k) assert(fabs(u.gas[k]-v.gas[k])<1.e-5);
        }
        for(int j=0;j<soil::n;++j) assert(fabs(x.subsurface.t[j]-y.subsurface.t[j])<.001);
        for(size_t j=0;j<x.frost.co2.t.size();++j)
            assert(fabs(x.frost.co2.t[j]-y.frost.co2.t[j])<.002);
        for(size_t j=0;j<x.frost.water.t.size();++j)
            assert(fabs(x.frost.water.t[j]-y.frost.water.t[j])<.002);
    }
}

inline void coupledCases(Device& device,const World& world) {
    // Exercise the packed layout, nonuniform pressure, exposed ice, a bare
    // surface, shadow, both directions of water transfer and the IR tail.
    constexpr int n=193;
    std::vector<Column> cells;
    std::vector<Climate::Pending> states(n);
    std::vector<co2::Input> inputs(n);
    std::vector<co2::Result> results(n);
    constexpr double durations[]={6.,120.,3600.,29586.};
    for(int i=0;i<n;++i) {
        const int id=(i*839)%cellCount;
        cells.push_back(world.climate.cells[id]);
        auto& c=cells.back();
        if(i%3==0) c.ice=.001;
        if(i%5==0) c.dry=0.;
        Climate::prepare(states[i],c,i%2 ? 675. : 0.,durations[(i/2)%4],
                         grid()[id].inertia,nullptr,id,0.,0.);
        Climate::pack(c,*states[i],inputs[i]);
    }
    co2::Times times;
    assert(device.dispatch(inputs.data(),results.data(),n,times)==Status::ready);
    int accepted=0,wet=0,evaporating=0,bare=0;
    double maxLayer=0.,maxSpace=0.,maxSurface=0.,maxWater=0.;
    for(int i=0;i<n;++i) {
        const auto& c=cells[i]; const auto& state=*states[i];
        const auto& q=state.phase; const auto& r=results[i];
        assert(r.valid());
        bool certified=false;
        const double moved=q.solve(r.interval,&certified);
        assert(moved==q.solve());
        if(q.search && !certified) continue;
        Climate::Solution solved{};
        double space=0.;
        if(!Climate::accept(c,state,moved,r,solved,space)) continue;
        ++accepted;
        bare+=!q.search;
        const auto ref=Climate::surface(c,q,moved);
        wet+=ref.water.frost>0.;
        evaporating+=ref.water.frost<0.;
        assert(fabs(ref.water.frost-solved.water.frost)<1.e-8 &&
               fabs(ref.water.bound-solved.water.bound)<1.e-8);
        maxWater=fmax(maxWater,fabs(ref.water.frost-r.frost));
        maxSurface=fmax(maxSurface,fabs(ref.temperature-r.surface));
        auto target=c;
        state.transport.finish(target.layers,ref.temperature);
        auto lw=state.lw;
        lw.upward(target,state.undergroundIR+q.radiating*ir::flux(ref.temperature),q.dt);
        maxSpace=fmax(maxSpace,fabs(lw.space-space));
        for(int j=0;j<layerCount;++j)
            maxLayer=fmax(maxLayer,fabs(lw.heating[j]-state.lw.heating[j]-r.heating[j]));
        auto bad=r;
        bad.heating[3]+=1.f;
        assert(!Climate::accept(c,state,moved,bad,solved,space));
        bad=r; bad.frost+=.01f;
        assert(!Climate::accept(c,state,moved,bad,solved,space));
        bad=r; bad.sensible+=1.f;
        assert(!Climate::accept(c,state,moved,bad,solved,space));
        bad=r; bad.space=NAN;
        assert(!bad.valid());
    }
    std::printf("Column: %d/%d accepted, H2O +%d/-%d, no CO2 search %d, max surface %.3g K, "
                "water %.3g kg/m2, upward layer %.3g, space %.3g W/m2\n",
                accepted,n,wet,evaporating,bare,maxSurface,maxWater,maxLayer,maxSpace);
    assert(accepted>n/2 && wet && evaporating && bare);
    assert(maxLayer<.001 && maxSpace<.001 && maxSurface<.00025 && maxWater<1.e-7);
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
    for(auto& q:equations) {
        co2::Input v{};
        q.pack(v);
        v.surface=160.f;
        v.kgPerPa=1.e-5f;
        for(int j=0;j<layerCount;++j) { v.offset[j]=180.f; v.capacity[j]=1000.f; }
        inputs.push_back(v);
    }
    std::vector<co2::Result> guesses(inputs.size());
    co2::Times times;
    assert(device.dispatch(inputs.data(),guesses.data(),unsigned(inputs.size()),times)==Status::ready);
    int accepted=0;
    for(unsigned i=0;i<inputs.size();++i) {
        const auto& q=equations[i];
        assert(guesses[i].valid());
        bool used=false;
        const double moved=q.solve(guesses[i].interval,&used);
        accepted+=used;
        assert(moved==q.solve() && moved<=q.gas && moved>=-100.);
        assert(q.solve(guesses[i].interval^(co2::bins/2))==moved);
        assert(q.solve(co2::bins)==moved);
        assert((moved>0.)==(q.amount>0.));
        const double t=q.temperature(160.,moved*latentCO2);
        assert(fabs(q.cost(t)-moved*latentCO2)<1.e-4);
    }
    assert(accepted>0);
    std::printf("CO2: %d/%zu certified intervals in boundary test\n",accepted,inputs.size());
}

inline void downwardCases(Device& device,const World& world) {
    constexpr unsigned n=131;
    std::vector<down::Input> inputs(n);
    std::vector<down::Result> results(n);
    std::vector<ir::Radiation> light;
    for(unsigned i=0;i<n;++i) {
        const auto& c=world.climate.cells[(i*53)%cellCount];
        light.emplace_back(c,Mixture(c.gas));
        down::pack(c,light.back(),i%2 ? 120. : 3600.,inputs[i]);
    }
    auto sweep=[&]() {
        co2::Times t;
        assert(device.beginDown(inputs.data(),results.data(),n,t)==Status::ready);
#ifdef _WIN32
        assert(device.beginDown(inputs.data(),results.data(),n,t)==Status::unavailable);
        assert(t.download==0);
#endif
        assert(device.endDown(t)==Status::ready);
        return t;
    };
    sweep();
    double maxFlux=0.;
    for(unsigned i=0;i<n;++i) {
        const auto& c=world.climate.cells[(i*53)%cellCount];
        const double dt=inputs[i].dt;
        auto reference=light[i];
        reference.downward(c,dt);
        auto bad=results[i];
        bad.heating[3]+=.2f;
        assert(!down::accept(c,dt,bad,light[i]));
        bad=results[i]; bad.beam[0]=NAN;
        assert(!down::accept(c,dt,bad,light[i]));
        assert(down::accept(c,dt,results[i],light[i]));
        double balance=light[i].down;
        maxFlux=fmax(maxFlux,fabs(reference.down-light[i].down));
        for(int j=0;j<layerCount;++j) {
            maxFlux=fmax(maxFlux,fabs(reference.heating[j]-light[i].heating[j]));
            balance+=light[i].heating[j];
        }
        assert(fabs(balance)<1.e-10);
    }
    assert(maxFlux<.001);
    std::printf("Downward IR: %u columns, max layer or surface flux error %.4g W/m2\n",n,maxFlux);
#ifdef _WIN32
    auto repeated=sweep();
    assert(repeated.bytes==0 && repeated.skipped==sizeof(down::Constants)+n*sizeof(down::Input));
    assert(repeated.download==n*sizeof(down::Result));
    auto previous=results;
    inputs[14].t[0]+=10.f;
    inputs[77].t[0]+=10.f;
    assert(sweep().bytes==2*sizeof(down::Input));
    for(unsigned i=0;i<n;++i)
        assert((previous[i].heating[0]!=results[i].heating[0])==(i==14 || i==77));
#endif
}

// Fail just after each transfer. Keep the CPU reference independent of
// the test device, including all earlier substeps and open cave mouths.
struct Interrupted final : co2::Backend {
    Device& device;
    unsigned fail;
    Interrupted(Device& d,unsigned phase):device(d),fail(phase) {}
    bool pipeline() const noexcept override { return true; }
    Status beginDown(const down::Input* in,down::Result* out,unsigned n,co2::Times& t) noexcept override {
        return device.beginDown(in,out,n,t);
    }
    Status endDown(co2::Times& t) noexcept override {
        auto status=device.endDown(t);
        return fail==1 ? Status::device : status;
    }
    Status thermal(const thermalgpu::Input* in,thermalgpu::Result* out,unsigned n,co2::Times& t) noexcept override {
        auto status=device.thermal(in,out,n,t);
        return fail==2 ? Status::memory : status;
    }
    Status dispatch(const co2::Input* in,co2::Result* out,unsigned n,co2::Times& t) noexcept override {
        auto status=device.dispatch(in,out,n,t);
        return fail==3 ? Status::device : status;
    }
    Status horizontal(const horizontal::Input*,horizontal::Result*,unsigned,co2::Times&) noexcept override {
        return Status::device;
    }
};
inline void failStages(Device& device,const World& initialState,const World& expected) {
    for(unsigned phase=1;phase<=4;++phase) {
        Interrupted fault(device,phase);
        Climate::Hybrid job(fault);
        World actual=initialState;
        actual.integrate(600,false,&job);
        assert(!job.work && job.status==(phase==2 ? Status::memory : Status::device));
        if(phase<4) same(expected,actual);
        else compareColumns(expected,actual,true); // vertical solve already committed
    }
}

inline void check() {
    Device device;
    assert(device.init(true)==Status::ready);
    boundaryCases(device);
    horizontalCases(device);
    thermalCases(device);
    Climate::Hybrid batch(device);
    Save cpu,hybrid;
    downwardCases(device,cpu.world);
    coupledCases(device,cpu.world);
    // Keep an incomplete staggered window in both directions across a save.
    const auto file=std::filesystem::temp_directory_path()/("mars-co2-"+
        std::to_string(std::chrono::steady_clock::now().time_since_epoch().count())+".mars");
    cpu.world.integrate(7);
    assert(storage::write(file,cpu) && storage::read(file,hybrid));
    for(unsigned n:{1u,10u,60u,600u,1u}) {
        cpu.world.integrate(n);
        hybrid.world.integrate(n,false,&batch);
        compareColumns(cpu.world,hybrid.world);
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
        compareColumns(cpu.world,hybrid.world);
        assert(batch.status==Status::ready && batch.active==cellCount && batch.accepted>cellCount/2);
    }
    {
        Simulation sim(&batch);
        auto paused=cpu.world;
        paused.paused=true;
        sim.restore(paused);
        sim.request(CalendarPlan{paused.ticks+sixSols,true});
        for(int j=0;j<3000 && sim.poll().completed==paused.ticks;++j)
            std::this_thread::sleep_for(std::chrono::milliseconds(10));
        assert(sim.poll().completed>paused.ticks);
        sim.cancelJump();
        assert(sim.sample().active==0);
        sim.request(CalendarPlan{paused.ticks+600,true});
        for(int j=0;j<3000 && !sim.poll().ready();++j)
            std::this_thread::sleep_for(std::chrono::milliseconds(10));
        assert(sim.acceptJump());
        const auto committed=sim.sample();
        assert(committed.active==batch.active && committed.accepted>0);
        sim.restore(paused);
        assert(sim.sample().active==0 && sim.sample().accepted==0);
    }
    const auto beforeFailure=cpu.world;
    cpu.world.integrate(600);
    failStages(device,beforeFailure,cpu.world);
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
    std::puts("Column: CPU/hybrid, short steps, calendar, save exchange and failover passed.");
}
} // namespace mars::testco2
