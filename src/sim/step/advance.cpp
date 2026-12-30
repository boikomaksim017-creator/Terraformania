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

// A short peak can disappear from the mean. Follow every illuminated
// hour on exposed glaciers and in caves. On other surfaces compare the
// peak unattenuated beam to the flux emitted at the local melting point.
// This is only a conservative scheduling signal: phase, absorbed power
// and actual water transfer are still solved inside exchange().
static bool resolveHours(const Column& c,int i,double peak) {
    if(!caveCells()[i].empty() || c.sheetMass()>0. || c.liquid>0.) return true;
    const double melt=water::melt(Mixture(c.gas).pressure());
    if(c.ground<melt && peak<ir::emissivity*ir::flux(melt)) return false;
    if(c.ice>0.) return true;
    for(const auto& b:c.strata.bed) if(b.ice()>0. || b.liquid>0.) return true;
    return false;
}

void Climate::advance(double mid,double dt,bool grouped,Hybrid* hybrid) {
    const auto& sites=grid();
    const Sun sun(mid);
    const double begin=mid-.5*dt;
    const int parts=grouped ? int(ceil(dt/3600.)) : 1;
    const double interval=dt/parts;
    // The projected incident power and eclipse loss use exactly the
    // same quadrature for locally refined and grouped columns.
    std::vector<Sun> localSuns;
    std::vector<double> shadow;
    double loss[cellCount]{};
    if(grouped) {
        localSuns.reserve(parts);
        shadow.resize(parts*cellCount);
        for(int j=0;j<parts;++j) {
            localSuns.emplace_back(begin+(j+.5)*interval);
            eclipseLoss(localSuns.back().time,interval,&shadow[j*cellCount]);
        }
    } else eclipseLoss(mid,dt,loss);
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
    // Accumulate exact incident energy at 6 s resolution. Integrate
    // short steps in staggered 120 s windows. Close at local midnight.
    // A substep ending at local midnight has already reset its
    // column. Horizontal circulation must preserve later extrema.
    bool refined[cellCount]{};
    if(hybrid) hybrid->active=hybrid->accepted=0;
    auto* batch=hybrid && hybrid->work ? hybrid : nullptr;
    auto solve=[&](Column& c) {
        const int i=int(&c-cells.data());
        const auto& s=sites[i];
        // Only independent final solves can share a dispatch. Earlier
        // cave substeps feed the next one and stay strictly sequential.
        auto last=[&](double flux,double seconds,double time,bool reset) {
            if(batch) {
                auto& slot=batch->work->slots[i];
                exchange(c,flux,seconds,s.inertia,this,i,time,nullptr,&slot.step);
                slot.reset=reset;
                return;
            } else exchange(c,flux,seconds,s.inertia,this,i,time);
            c.observe(c.nearAir,reset);
        };
        double light=0.;
        if(grouped) {
            double peak=0.;
            for(int j=0;j<parts;++j) {
                const auto& sub=localSuns[j];
                const double flux=sub.flux*fmax(0.,s.normal.dot(sub.dir));
                const double blocked=fmin(flux,shadow[j*cellCount+i]);
                const double irradiance=illumination*(flux-blocked);
                c.meter.occulted+=interval*illumination*blocked;
                light+=interval*irradiance;
                peak=fmax(peak,irradiance);
            }
            refined[i]=resolveHours(c,i,peak);
        } else {
            const double flux=sun.flux*fmax(0.,s.normal.dot(sun.dir));
            c.meter.occulted+=dt*illumination*fmin(flux,loss[i]);
            light=dt*illumination*fmax(0.,flux-loss[i]);
        }
        if(refined[i]) {
            if(c.pending>0.) {
                exchange(c,c.sunlight/c.pending,c.pending,s.inertia,this,i,
                         begin-.5*c.pending);
                c.sunlight=c.pending=0.;
            }
            const double noon=(i%gridW+.5)*tau/gridW+tau*.5;
            const double fraction=positive(before-noon)/positive(before-after);
            const int rollover=midnight[i%gridW] ? std::min(parts-1,int(parts*fraction)) : -1;
            for(int j=0;j<parts;++j) {
                const auto& sub=localSuns[j];
                const double flux=sub.flux*fmax(0.,s.normal.dot(sub.dir));
                const double irradiance=illumination*fmax(0.,flux-shadow[j*cellCount+i]);
                if(j+1==parts) last(irradiance,interval,sub.time,j==rollover);
                else {
                    exchange(c,irradiance,interval,s.inertia,this,i,sub.time);
                    c.observe(c.nearAir,j==rollover);
                }
            }
            return;
        }
        c.sunlight+=light;
        c.pending+=dt;
        const uint64_t offset=(i*37+i/gridW)%20;
        if(!midnight[i%gridW] && (firstTick+offset)/20==(lastTick+offset)/20) return;
        last(c.sunlight/c.pending,c.pending,mid+.5*(dt-c.pending),midnight[i%gridW]);
        c.sunlight=c.pending=0.;
    };
    eachColumn(cells,solve);
    if(batch) batch->complete(cells);
    // Absolute tick boundaries retain the unfinished part of the 600 s
    // exchange window even across saves and changes of simulation speed.
    constexpr uint64_t cadence=100;
    if(lastTick/cadence==firstTick/cadence) return;
    const double elapsed=6.*cadence*double(lastTick/cadence-firstTick/cadence);
    const int steps=int(ceil(elapsed/3600.));
    for(int k=0;k<steps;++k) windPotential+=wind::advance(cells,sites,elapsed/steps);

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
        c.observe(c.nearAir,midnight[i%gridW] && !refined[i]);
    }
    history.escaped+=removed;
}

} // namespace mars
