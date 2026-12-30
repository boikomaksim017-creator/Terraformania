#include "climate.hpp"

#ifdef _MSC_VER
#include <execution>
#endif

namespace mars {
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
#ifdef _MSC_VER
    std::for_each(std::execution::par,cells.begin(),cells.end(),apply);
#else
    std::for_each(cells.begin(),cells.end(),apply);
#endif
    for(auto& slot:w.slots) if(slot.step) {
        accepted+=slot.used;
        slot.step.reset();
    }
    if(status!=co2::Status::ready) work.reset();
}

void Climate::advance(double mid,double dt,bool average,Hybrid* hybrid) {
    const auto& sites=grid();
    const Sun sun(mid);
    double loss[cellCount]{};
    if(!average) eclipseLoss(mid,dt,loss);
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
    double daily[gridH]{};
    if(average) for(int y=0;y<gridH;++y) daily[y]=dayMean(sites[y*gridW].normal,sun);
    // Accumulate exact incident energy at 6 s resolution. Integrate
    // short steps in staggered 120 s windows. Close at local midnight.
    double slopes[cellCount]{};
    for(int i:caveColumns()) {
        const uint64_t offset=(i*37+i/gridW)%20;
        if(midnight[i%gridW] || (firstTick+offset)/20!=(lastTick+offset)/20) slopes[i]=gradient(i);
    }
    // The saturation curve and shaft illumination are nonlinear.
    // On long jumps resolve day/night together in each connected
    // exterior column and its caves. Keep horizontal exchange on
    // the common world clock, with no second visit to these cells.
    std::vector<Sun> localSuns;
    const double begin=mid-.5*dt;
    const int parts=average ? int(ceil(dt/3600.)) : 1;
    const double interval=dt/parts;
    if(average) {
        localSuns.reserve(parts);
        for(int j=0;j<parts;++j) localSuns.emplace_back(begin+(j+.5)*interval);
    }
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
                exchange(c,flux,seconds,s.inertia,this,i,time,slopes[i],nullptr,&slot.step);
                slot.reset=reset;
                return;
            } else exchange(c,flux,seconds,s.inertia,this,i,time,slopes[i]);
            c.observe(c.nearAir,reset);
        };
        if(average && !caveCells()[i].empty()) {
            if(c.pending>0.) {
                exchange(c,c.sunlight/c.pending,c.pending,s.inertia,this,i,
                         begin-.5*c.pending,slopes[i]);
                c.sunlight=c.pending=0.;
            }
            const double noon=(i%gridW+.5)*tau/gridW+tau*.5;
            const double fraction=positive(before-noon)/positive(before-after);
            const int rollover=midnight[i%gridW] ? std::min(parts-1,int(parts*fraction)) : -1;
            for(int j=0;j<parts;++j) {
                const auto& sub=localSuns[j];
                const double irradiance=illumination*sub.flux*fmax(0.,s.normal.dot(sub.dir));
                if(j+1==parts) last(irradiance,interval,sub.time,j==rollover);
                else {
                    exchange(c,irradiance,interval,s.inertia,this,i,sub.time,slopes[i]);
                    c.observe(c.nearAir,j==rollover);
                }
            }
            return;
        }
        const double cosine=average ? daily[i/gridW] : fmax(0.,s.normal.dot(sun.dir));
        c.meter.occulted+=dt*illumination*fmin(sun.flux*cosine,loss[i]);
        c.sunlight+=dt*illumination*fmax(0.,sun.flux*cosine-loss[i]);
        c.pending+=dt;
        const uint64_t offset=(i*37+i/gridW)%20;
        if(!midnight[i%gridW] && (firstTick+offset)/20==(lastTick+offset)/20) return;
        last(c.sunlight/c.pending,c.pending,mid+.5*(dt-c.pending),midnight[i%gridW]);
        c.sunlight=c.pending=0.;
    };
#ifdef _MSC_VER
    std::for_each(std::execution::par,cells.begin(),cells.end(),solve);
#else
    std::for_each(cells.begin(),cells.end(),solve);
#endif
    if(batch) batch->complete(cells);
    // Horizontal circulation mixes corresponding pressure levels only.
    // Keep reductions in fixed order independently of worker scheduling.
    constexpr uint64_t cadence=100;
    if(lastTick/cadence==firstTick/cadence) return;
    const double elapsed=6.*cadence*double(lastTick/cadence-firstTick/cadence);
    const double rate=-expm1(-elapsed/(solSeconds*2.5));
    double weight[cellCount]{},areaSum=0.;
    Profile global{};
    double energy[layerCount]{},incoming[layerCount]{};
    for(int i=0;i<cellCount;++i) {
        const auto& s=sites[i];
        const auto& c=cells[i];
        weight[i]=exp(-gravity*s.elevation*Mixture(c.gas).molar()/(gasConstant*c.air));
        areaSum+=s.area*weight[i];
        for(int j=0;j<layerCount;++j) {
            const auto& l=c.layers[j];
            energy[j]+=s.area*l.heat();
            for(int k=0;k<gasCount;++k) global[j].gas[k]+=s.area*l.gas[k];
        }
    }
    // Remove the O2 equivalent of the escaping flux at the top.
    const double oxygen=global[layerCount-1].gas[O2];
    const double escape=oxygen>0. ? fmin(1.,escapeRate(sun)*elapsed/oxygen) : 0.;
    for(int j=0;j<layerCount;++j) {
        incoming[j]=energy[j]*rate/areaSum;
        for(double& v:global[j].gas) v*=rate/areaSum;
    }
    double escaped[cellCount]{};
    auto circulate=[&](Column& c) {
        const int i=int(&c-cells.data());
        for(int j=0;j<layerCount;++j) {
            auto& l=c.layers[j];
            const double retained=l.heat()*(1.-rate);
            for(int k=0;k<gasCount;++k)
                l.gas[k]=(1.-rate)*l.gas[k]+weight[i]*global[j].gas[k];
            l.temperature=(retained+weight[i]*incoming[j])/l.capacity();
        }
        double& top=c.layers.back().gas[O2];
        const double previous=top;
        top-=previous*escape;
        escaped[i]=(previous-top)*sites[i].area;
        c.meter.escape+=(previous-top)*gases[O2].cp*c.layers.back().temperature;
        vertical::equilibrate(c);
        c.observe(c.nearAir,midnight[i%gridW] && !(average && !caveCells()[i].empty()));
    };
#ifdef _MSC_VER
    std::for_each(std::execution::par,cells.begin(),cells.end(),circulate);
#else
    std::for_each(cells.begin(),cells.end(),circulate);
#endif
    double removed=0.;
    for(double amount:escaped) removed+=amount;
    history.escaped+=removed;
}

} // namespace mars
