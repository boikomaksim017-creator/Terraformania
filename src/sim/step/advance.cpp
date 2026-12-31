#include "climate.hpp"

#ifdef _MSC_VER
#include <execution>
#endif

namespace mars {
// Only independent column solves may be scheduled in parallel. Global
// sums, orbital forcing and the hydraulic clock retain their fixed order.
template<class Work>
static void eachColumn(std::vector<Column>& cells,Work work) {
#ifdef _MSC_VER
    std::for_each(std::execution::par,cells.begin(),cells.end(),work);
#elif defined(_OPENMP)
#pragma omp parallel for schedule(dynamic,64)
    for(int i=0;i<cellCount;++i) work(cells[i]);
#else
    std::for_each(cells.begin(),cells.end(),work);
#endif
}

void Climate::Hybrid::complete(std::vector<Column>& cells) {
    active=accepted=0;
    times={};
    auto& w=*work;
    for(auto& slot:w.slots) if(slot.step) {
        slot.index=active;
        pack(cells[&slot-w.slots],*slot.step,w.input[active++]);
    }
    if(!active) return;
    status=backend.dispatch(w.input,w.results,active,times);
    if(status==co2::Status::ready) {
        ++batches;
        for(unsigned j=0;j<active;++j)
            if(!w.results[j].valid()) { status=co2::Status::invalid; break; }
    }
    // Even on loss after upload, all prepared columns still have
    // their FP64 input. Complete once, without replaying IR or caves.
    auto apply=[&](Column& c) {
        auto& slot=w.slots[&c-cells.data()];
        if(!slot.step) return;
        const auto* r=status==co2::Status::ready ? &w.results[slot.index] : nullptr;
        bool certified=false;
        const auto& q=slot.step->phase;
        const double moved=q.solve(r ? r->interval : co2::none,&certified);
        slot.used=finish(c,*slot.step,moved,(!q.search || certified) ? r : nullptr);
        c.observe(c.nearAir,slot.reset);
    };
    eachColumn(cells,apply);
    for(auto& slot:w.slots) if(slot.step) {
        accepted+=slot.used;
        slot.step.reset();
    }
    if(status!=co2::Status::ready) work.reset();
}

void Climate::advance(double mid,double dt,Hybrid* hybrid) {
    const auto& sites=grid();
    const Sun sun(mid);
    double loss[cellCount]{};
    eclipseLoss(mid,dt,loss);
    history.impacts=Impact::countAt(uint64_t(round((mid+dt*.5)/6.)));
    // Reset each longitude's measured extrema when its local sol starts.
    bool midnight[gridW]{};
    const double before=Sun(mid-dt*.5).dir.longitude();
    const double after=Sun(mid+dt*.5).dir.longitude();
    for(int x=0;x<gridW;++x) {
        const double noon=(x+.5)*tau/gridW+tau*.5;
        midnight[x]=positive(noon-after)<positive(noon-before);
    }
    const uint64_t firstTick=uint64_t(round((mid-.5*dt)/6.));
    const uint64_t lastTick=firstTick+uint64_t(round(dt/6.));
    // Stagger the short thermal windows, closing every outstanding
    // ledger before the same wind exchange or local midnight.
    constexpr uint64_t cadence=100;
    const auto windWindows=lastTick/cadence-firstTick/cadence;
    if(hybrid) hybrid->active=hybrid->accepted=0;
    auto* batch=hybrid && hybrid->work ? hybrid : nullptr;
    auto solve=[&](Column& c) {
        const int i=int(&c-cells.data());
        const auto& s=sites[i];
        const double flux=sun.flux*fmax(0.,s.normal.dot(sun.dir));
        c.meter.occulted+=dt*illumination*fmin(flux,loss[i]);
        c.sunlight+=dt*illumination*fmax(0.,flux-loss[i]);
        c.pending+=dt;
        const uint64_t offset=(i*37+i/gridW)%20;
        const bool reset=midnight[i%gridW];
        if(!windWindows && !reset && (firstTick+offset)/20==(lastTick+offset)/20) return;
        auto* slot=batch ? &batch->work->slots[i] : nullptr;
        exchange(c,c.sunlight/c.pending,c.pending,s.inertia,this,i,
                 mid+.5*(dt-c.pending),nullptr,slot ? &slot->step : nullptr);
        // A workspace alone does not defer a solve. Observe here unless
        // complete() will actually finish this particular column.
        if(slot && slot->step) slot->reset=reset;
        else c.observe(c.nearAir,reset);
        c.sunlight=c.pending=0.;
    };
    eachColumn(cells,solve);
    if(batch) batch->complete(cells);
    // Absolute tick boundaries retain the unfinished part of the 600 s
    // exchange window even across saves and changes of simulation speed.
    if(!windWindows) return;
    const double elapsed=6.*cadence*double(windWindows);
    windPotential+=wind::advance(cells,sites,elapsed);

    // Keep the previous oxygen-equivalent escape law as a separate
    // boundary sink. Departing gas carries its kinetic energy as well.
    double oxygen=0.;
    for(int i=0;i<cellCount;++i)
        oxygen+=sites[i].area*cells[i].layers.back().gas[O2];
    const double escape=oxygen>0. ? fmin(1.,escapeRate(sun)*elapsed/oxygen) : 0.;
    double removed=0.;
    for(int i=0;i<cellCount;++i) {
        auto& c=cells[i];
        auto& l=c.layers.back();
        const double previous=l.gas[O2];
        l.gas[O2]-=previous*escape;
        const double lost=previous-l.gas[O2];
        removed+=lost*sites[i].area;
        c.meter.escape+=lost*(gases[O2].cp*l.temperature+.5*c.wind.back().squared());
        if(lost>0.) c.collectAir();
        c.observe(c.nearAir,midnight[i%gridW]);
    }
    history.escaped+=removed;
}

} // namespace mars
