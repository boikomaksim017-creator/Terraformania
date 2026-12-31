#pragma once
#include "../src/storage/save.hpp"
#include "../src/runtime/session.hpp"
#include <cassert>
#include <cstdio>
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
    static float weight(uint j) { return co2::spectralValue(j); }
#define CYCLE
#define EACH
#define ARG const Input&
#include "../src/compute/d3d11/column.hlsl"
#undef ARG
#undef EACH
#undef CYCLE
    std::vector<ir::Spectrum> lookup;
    const ir::OpticalInput* paths=nullptr;
    ir::Slabs* depths=nullptr;
    double getPath(uint id,uint k) const { return paths[id].value[k]; }
    uint getRow(uint id,uint k) const { return paths[id].row[k]; }
    double coefficient(uint r,uint b) const { return lookup[r][b]; }
    void writeDepth(uint id,uint j,uint b,double q) { depths[id][j][b]=q; }
#define EXACT
#define SPECIES_LOOP
#define LAYERS_LOOP
#include "../src/compute/d3d11/opacity.hlsl"
#undef LAYERS_LOOP
#undef SPECIES_LOOP
#undef EXACT
    bool supportsOptics() const noexcept override { return true; }
    Status optics(const ir::OpticalInput* in,ir::Slabs* out,unsigned n,co2::Times&) noexcept override {
        paths=in; depths=out;
        for(unsigned id=0;id<n;++id) for(unsigned b=0;b<ir::bands;++b) opacityStep(id,b);
        return Status::ready;
    }
    Status init(bool) {
        lookup.resize(ir::tableRows);
        ir::opticalTable(lookup.data());
        return Status::ready;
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
            assert(p.gas==q.gas && p.temperature==q.temperature && p.cloud==q.cloud && p.drops==q.drops);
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
            assert(hypot(x.wind[j].east-y.wind[j].east,x.wind[j].north-y.wind[j].north)<.001);
            const auto& u=x.layers[j]; const auto& v=y.layers[j];
            assert(fabs(u.temperature-v.temperature)<.002 && fabs(u.cloud-v.cloud)<1.e-6 &&
                   fabs(u.drops-v.drops)<1.e-6);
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
                         grid()[id].inertia,nullptr,id,0.);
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

// Compare the upward sweep including a frozen cloud profile with the FP64
// reference. The second dispatch removes only cloud opacity: the same
// incoming IR, heat capacity, sunlight and surface solution are used.
inline void cloudCases(Device& device,const World& world) {
    constexpr int id=cellCount/2;
    constexpr unsigned n=24;
    std::vector<Column> cells(n,world.climate.cells[id]);
    std::vector<Climate::Pending> states(n);
    std::vector<co2::Input> inputs(n);
    std::vector<co2::Result> results(n),transparent(n);
    constexpr double mass[]={1.e-7,.0001,.004,.08}; // kg/m²
    for(unsigned i=0;i<n;++i) {
        auto& c=cells[i];
        const unsigned phase=i%3;
        const int level=phase==0 ? 5 : 3;
        const double t=phase==0 ? 209. : phase==1 ? 277. : water::triple;
        for(auto& layer:c.layers) {
            if(phase) for(double& kg:layer.gas) kg*=8.;
            layer.temperature=t;
        }
        c.ground=t+16.;
        auto& cloud=c.layers[level];
        cloud.cloud=mass[i/6];
        cloud.drops=cloud.cloud*(phase==0 ? 0. : phase==1 ? 1. : .4);
        const double ice=cloud.cloud-cloud.drops,drops=cloud.drops;
        c.collectAir();
        Climate::prepare(states[i],c,i/3%2 ? 540. : 0.,120.,grid()[id].inertia,nullptr,id,0.);
        Climate::pack(c,*states[i],inputs[i]);
        assert(inputs[i].cloudIce[level]==float(ice) && inputs[i].cloudDrops[level]==float(drops));
    }
    co2::Times times;
    assert(device.dispatch(inputs.data(),results.data(),n,times)==Status::ready);
    for(auto& input:inputs) for(int j=0;j<layerCount;++j)
        input.cloudIce[j]=input.cloudDrops[j]=0.f;
    assert(device.dispatch(inputs.data(),transparent.data(),n,times)==Status::ready);
    double maxLayer=0.,maxSpace=0.,effect[3]{};
    for(unsigned i=0;i<n;++i) {
        const auto& c=cells[i];
        const auto& state=*states[i];
        const auto& r=results[i];
        assert(r.valid() && transparent[i].valid());
        const double moved=state.phase.solve();
        Climate::Solution solved{};
        double space=0.;
        assert(Climate::accept(c,state,moved,r,solved,space));
        auto target=c;
        state.transport.finish(target.layers,solved.temperature);
        auto lw=state.lw;
        lw.upward(target,state.undergroundIR+state.phase.radiating*ir::flux(solved.temperature),state.phase.dt);
        auto corrected=state.lw;
        const double outgoing=state.undergroundIR+state.phase.radiating*ir::flux(solved.temperature);
        assert(corrected.upward(target,outgoing,state.phase.dt,r.heating));
        assert(fabs(corrected.space-lw.space)<1.e-10);
        auto biased=r;
        // A pair of compensating errors escapes a check of only the
        // outgoing sum. Reject it locally and complete the sweep once.
        biased.heating[2]+=.01f;
        biased.heating[3]-=.01f;
        auto fallback=state.lw;
        assert(!fallback.upward(target,outgoing,state.phase.dt,biased.heating));
        assert(fabs(fallback.space-lw.space)<1.e-10);
        for(int j=0;j<layerCount;++j) {
            assert(fabs(corrected.heating[j]-lw.heating[j])<1.e-10);
            assert(fabs(fallback.heating[j]-lw.heating[j])<1.e-10);
        }
        maxSpace=fmax(maxSpace,fabs(lw.space-r.space));
        for(int j=0;j<layerCount;++j)
            maxLayer=fmax(maxLayer,fabs(lw.heating[j]-state.lw.heating[j]-r.heating[j]));
        effect[i%3]=fmax(effect[i%3],fabs(r.space-transparent[i].space));
    }
    std::printf("Cloud IR: %u day/night cases, max layer %.5g, space %.5g W/m2; "
                "peak response to ice, drops, mixed %.5g %.5g %.5g W/m2\n",
                n,maxLayer,maxSpace,effect[0],effect[1],effect[2]);
    assert(maxLayer<.001 && maxSpace<.001);
    for(double delta:effect) assert(delta>.01);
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

inline void checkOptics(Device& device,const World& world) {
    if(!device.supportsOptics()) {
        std::puts("FP64 shader operations unavailable, optical depth stays on CPU.");
        return;
    }
    constexpr unsigned n=131;
    std::vector<ir::OpticalInput> inputs(n);
    std::vector<ir::Slabs> expected(n),actual(n);
    for(unsigned i=0;i<n;++i) {
        auto c=world.climate.cells[(i*317)%cellCount];
        if(i%3) {
            for(int j=0;j<layerCount;++j) {
                auto& l=c.layers[j];
                l.temperature=100.+53.*j;
                for(int k=0;k<gasCount;++k) {
                    const double trace=std::ldexp(1.,int((i+k*7+j)%63)-42);
                    l.gas[k]+=trace;
                }
            }
            c.collectAir();
        }
        ir::packOptics(c,inputs[i]);
        expected[i]=ir::absorption(c,Mixture(c.gas));
    }
    co2::Times times;
    assert(device.optics(inputs.data(),actual.data(),n,times)==Status::ready);
    assert(actual==expected);
    std::puts("IR: FP64 equivalent gas paths and collision absorption match in all 131 x 96 bins.");
}

inline void check() {
    Device device;
    assert(device.init(true)==Status::ready);
    boundaryCases(device);
    Climate::Hybrid batch(device);
    Save cpu,hybrid;
    checkOptics(device,cpu.world);
    coupledCases(device,cpu.world);
    cloudCases(device,cpu.world);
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
        if(device.supportsOptics()) assert(batch.opticalCount==cellCount && batch.opticalBytes);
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
