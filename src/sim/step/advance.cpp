#include "climate.hpp"

#ifdef _MSC_VER
#include <execution>
#endif

namespace mars {
namespace {
template<class F> void visit(Column* first,unsigned count,F fn) {
#ifdef _MSC_VER
    std::for_each(std::execution::par,first,first+count,fn);
#else
    std::for_each(first,first+count,fn);
#endif
}
}

void Climate::Hybrid::complete(Climate& planet,unsigned base,unsigned size) {
    auto& w=*work;
    auto* tile=planet.cells.data()+base;
    unsigned n=0;
    for(unsigned i=0;i<size;++i) if(w.slots[i].last.seconds) w.slots[i].index=n++;
    if(!n) return;
    active+=n;
    const auto& sites=grid();
    const bool pipeline=backend.pipeline();
    const bool spectralPass=backend.spectraOnDevice();
    auto each=[&](auto fn) {
        visit(tile,size,[&](Column& c) {
            const unsigned i=unsigned(&c-tile);
            auto& s=w.slots[i];
            if(s.last.seconds) fn(c,s,base+i,s.index);
        });
    };
    if(pipeline) {
        each([&](Column& c,Slot& s,unsigned,unsigned j) {
            if(spectralPass) {
                s.light.emplace();
                s.traces=spectral::pack(c,s.last.seconds,w.composition[j],w.trace[j]);
            } else {
                s.light.emplace(c,Mixture(c.gas));
                down::pack(c,*s.light,s.last.seconds,w.atmosphere[j]);
            }
        });
        if(spectralPass) {
            const bool extra=std::any_of(w.slots.get(),w.slots.get()+size,
                [](const Slot& s) { return s.last.seconds && s.traces; });
            status=backend.beginSpectral(w.composition.get(),extra ? w.trace.get() : nullptr,w.light.get(),n,times);
        } else status=backend.beginDown(w.atmosphere.get(),w.light.get(),n,times);
        if(status==co2::Status::ready) {
            // The context has queued the copy. Build soil conductances and
            // pack rock and ice state before waiting on the staging buffer.
            each([&](Column& c,Slot& s,unsigned i,unsigned j) {
                s.bed.emplace(c.medium(sites[i].inertia));
                thermalgpu::pack(c,s.last.flux,s.last.seconds,*s.bed,w.material[j]);
            });
            status=backend.endDown(times);
        }
        if(status==co2::Status::ready) {
            each([&](Column& c,Slot& s,unsigned,unsigned j) {
                s.optics=down::accept(c,s.last.seconds,w.light[j],*s.light);
                if(!s.optics) return;
                auto& v=w.material[j];
                v.down=float(s.light->down);
                for(int k=0;k<layerCount;++k) {
                    const auto& l=c.layers[k];
                    const double incident=.07*s.last.flux*sigmaGrid.part[k];
                    const float t=float(l.temperature+s.last.seconds*(s.light->heating[k]+incident)/l.capacity());
                    if(k) v.layerT[k-1]=t;
                    else v.lowAir=t;
                }
            });
            for(unsigned i=0;i<size;++i)
                if(w.slots[i].last.seconds && !w.slots[i].optics) status=co2::Status::invalid;
            if(status==co2::Status::ready) status=backend.thermal(w.material.get(),w.heat.get(),n,times);
        }
    }
    const auto ready=co2::Status::ready;
    auto reference=[&](Column& c,Slot& s,unsigned i) {
        const auto& d=s.last;
        // Only a host spectrum can be reused after a failed submission.
        if(spectralPass) s.light.reset();
        if(s.light) {
            s.light->beam={};
            s.light->heating={};
            s.light->down=0.;
            s.light->downward(c,d.seconds);
        }
        prepare(s.step,c,d.flux,d.seconds,sites[i].inertia,&planet,int(i),d.time,d.gradient,
                s.light ? &*s.light : nullptr,s.bed ? &*s.bed : nullptr);
        s.trial=false;
    };
    if(status==ready) {
        each([&](Column& c,Slot& s,unsigned i,unsigned j) {
            const auto& d=s.last;
            // Keep the exact FP64 phase boundary for dry ice, including
            // first deposition. Caves have external state and run once.
            s.trial=pipeline && !c.dry && caveCells()[i].empty() && !c.strata.drive &&
                w.heat[j].valid();
            if(s.trial) {
                auto& next=w.trial[j];
                next=c;
                prepare(s.step,next,d.flux,d.seconds,sites[i].inertia,&planet,int(i),d.time,d.gradient,
                        &*s.light,&*s.bed,&w.heat[j]);
                if(s.step->phase.amount!=0.) s.trial=false;
            }
            if(!s.trial) reference(c,s,i);
            pack(s.trial ? w.trial[j] : c,*s.step,w.input[j],backend.resident());
        });
        status=pipeline ? backend.columns(w.input.get(),w.results.get(),n,times)
                        : backend.dispatch(w.input.get(),w.results.get(),n,times);
        if(status==ready) {
            ++batches;
            for(unsigned j=0;j<n;++j)
                if(!w.results[j].valid()) { status=co2::Status::invalid; break; }
        }
    }
    each([&](Column& c,Slot& s,unsigned i,unsigned j) {
        // An interrupted trial cannot have touched inventories, meters
        // or caves. Complete an already prepared reference exactly once.
        if(status!=ready && (!s.step || s.trial)) reference(c,s,i);
        const auto* r=status==ready ? &w.results[j] : nullptr;
        bool certified=false;
        const auto& q=s.step->phase;
        const double moved=q.solve(r ? r->interval : co2::none,&certified);
        Column& target=s.trial ? w.trial[j] : c;
        s.used=finish(target,*s.step,moved,(!q.search || certified) ? r : nullptr,
                      spectralPass && s.trial ? &c : nullptr);
        if(s.trial) c=target;
        c.observe(c.nearAir,s.reset);
    });
    for(unsigned i=0;i<size;++i) {
        auto& s=w.slots[i];
        if(!s.last.seconds) continue;
        accepted+=s.used;
        s.last={};
        s.step.reset();
        s.bed.reset();
        s.light.reset();
    }
    if(status!=ready) { work.reset(); winds.reset(); }
}

bool Climate::Hybrid::transport(const std::vector<Column>& cells,double rate,double* weights) {
    if(!backend.pipeline() || !work) return false;
    if(!winds) winds.reset(new(std::nothrow) horizontal::Result[cellCount]);
    if(!winds) status=co2::Status::memory;
    const auto& sites=grid();
    for(unsigned base=0;base<cellCount && status==co2::Status::ready;base+=limit) {
        const unsigned n=std::min(limit,cellCount-base);
        for(unsigned j=0;j<n;++j) {
            const unsigned i=base+j;
            weights[i]=horizontal::pack(cells[i],sites[i].elevation,rate,work->donor[j]);
        }
        status=backend.horizontal(work->donor.get(),winds.get()+base,n,times);
        if(status==co2::Status::ready) for(unsigned j=0;j<n;++j)
            if(!winds[base+j].valid()) { status=co2::Status::invalid; break; }
    }
    if(status==co2::Status::ready) return true;
    work.reset();
    winds.reset();
    return false;
}

void Climate::advance(double mid,double dt,bool average,Hybrid* hybrid) {
    const auto& sites=grid();
    const Sun sun(mid);
    std::vector<double> loss(cellCount);
    if(!average) eclipseLoss(mid,dt,loss.data());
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
    std::vector<double> slopes(cellCount);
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
    if(hybrid) {
        hybrid->active=hybrid->accepted=0;
        hybrid->times={};
    }
    unsigned base=0;
    auto* batch=hybrid && hybrid->work ? hybrid : nullptr;
    auto solve=[&](Column& c) {
        const int i=int(&c-cells.data());
        const auto& s=sites[i];
        // Only independent final solves can share a dispatch. Earlier
        // cave substeps feed the next one and stay strictly sequential.
        auto last=[&](double flux,double seconds,double time,bool reset) {
            if(batch) {
                auto& slot=batch->work->slots[i-base];
                exchange(c,flux,seconds,s.inertia,this,i,time,slopes[i],nullptr,&slot.last);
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
    while(base<cellCount) {
        const unsigned tileSize=batch ? std::min(batch->limit,cellCount-base) : cellCount-base;
        visit(cells.data()+base,tileSize,solve);
        if(batch) {
            batch->complete(*this,base,tileSize);
            if(!batch->work) batch=nullptr;
        }
        base+=tileSize;
    }
    // Horizontal circulation mixes corresponding pressure levels only.
    // Keep reductions in fixed order independently of worker scheduling.
    constexpr uint64_t cadence=100;
    if(lastTick/cadence==firstTick/cadence) return;
    const double elapsed=6.*cadence*double(lastTick/cadence-firstTick/cadence);
    const double rate=-expm1(-elapsed/(solSeconds*2.5));
    std::vector<double> weight(cellCount);
    const auto* winds=batch && batch->transport(cells,rate,weight.data()) ? batch->winds.get() : nullptr;
    double areaSum=0.;
    Profile global{};
    double energy[layerCount]{},incoming[layerCount]{};
    for(int i=0;i<cellCount;++i) {
        const auto& s=sites[i];
        const auto& c=cells[i];
        weight[i]=winds ? horizontal::weight(weight[i],winds+i)
                        : exp(-gravity*s.elevation*Mixture(c.gas).molar()/(gasConstant*c.air));
        areaSum+=s.area*weight[i];
        for(int j=0;j<layerCount;++j) {
            const auto& l=c.layers[j];
            energy[j]+=s.area*(winds ? horizontal::exported(l,j,rate,winds+i) : l.heat());
            for(int k=0;k<gasCount;++k) global[j].gas[k]+=s.area*l.gas[k];
        }
    }
    // Remove the O2 equivalent of the escaping flux at the top.
    const double oxygen=global[layerCount-1].gas[O2];
    const double escape=oxygen>0. ? fmin(1.,escapeRate(sun)*elapsed/oxygen) : 0.;
    for(int j=0;j<layerCount;++j) {
        incoming[j]=winds ? energy[j]/areaSum : energy[j]*rate/areaSum;
        for(double& v:global[j].gas) v*=rate/areaSum;
    }
    std::vector<double> escaped(cellCount);
    auto balance=[&](Column& c,const double* saturation) {
        const int i=int(&c-cells.data());
        vertical::equilibrateRemapped(c,saturation);
        c.observe(c.nearAir,midnight[i%gridW] && !(average && !caveCells()[i].empty()));
    };
    auto circulate=[&](Column& c,double* temperatures) {
        const int i=int(&c-cells.data());
        for(int j=0;j<layerCount;++j) {
            auto& l=c.layers[j];
            const double retained=winds ? l.heat()-horizontal::exported(l,j,rate,winds+i)
                                        : l.heat()*(1.-rate);
            for(int k=0;k<gasCount;++k)
                l.gas[k]=(1.-rate)*l.gas[k]+weight[i]*global[j].gas[k];
            l.temperature=(retained+weight[i]*incoming[j])/l.capacity();
        }
        double& top=c.layers.back().gas[O2];
        const double previous=top;
        top-=previous*escape;
        escaped[i]=(previous-top)*sites[i].area;
        c.meter.escape+=(previous-top)*gases[O2].cp*c.layers.back().temperature;
        vertical::remap(c.layers);
        if(temperatures) {
            for(int j=0;j<layerCount;++j) temperatures[j]=c.layers[j].temperature;
        } else balance(c,nullptr);
    };
    if(winds && batch->backend.saturationOnDevice()) {
        auto& w=*batch->work;
        for(unsigned start=0;start<cellCount;start+=batch->limit) {
            auto* tile=cells.data()+start;
            const auto count=std::min(batch->limit,cellCount-start);
            const auto ready=co2::Status::ready;
            visit(tile,count,[&](Column& c) {
                circulate(c,batch->status==ready ? w.temperatures.get()+(&c-tile)*layerCount : nullptr);
            });
            if(batch->status!=ready) continue;
            batch->status=batch->backend.equilibrium(w.temperatures.get(),w.saturation.get(),count,batch->times);
            // Never replay the exchange or escape if the device failed.
            visit(tile,count,[&](Column& c) {
                balance(c,batch->status==ready ? w.saturation.get()+(&c-tile)*layerCount : nullptr);
            });
        }
        if(batch->status!=co2::Status::ready) { batch->work.reset(); batch->winds.reset(); }
    } else visit(cells.data(),cellCount,[&](Column& c) { circulate(c,nullptr); });
    double removed=0.;
    for(double amount:escaped) removed+=amount;
    history.escaped+=removed;
}

} // namespace mars
