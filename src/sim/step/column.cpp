#include "climate.hpp"

namespace mars {
// A change of sign in vapour exchange is different from ongoing frost
// deposition/sublimation. Estimate demand at the uncooled surface, before
// latent heat limits the flux. This only schedules a convergence check.
static bool phaseRisk(const Column& before,const Column& c,const Climate::SurfaceStep& state) {
    const auto& q=state.phase;
    if(c.liquid>0. || (c.dry>0. && q.amount==-c.dry) ||
       (c.dry==0. && q.amount>0.)) return true;
    const double ice=c.ice+c.sheetMass(),vapour=c.layers.front().gas[Vapour];
    if(!ice && !vapour) return false;
    const double t=state.separate ? c.glacierT : q.temperature(c.ground,q.amount*latentCO2);
    const double pressure=q.mass*gravity;
    const double sat=saturationPa(t);
    if(ice>0. && (t>=water::melt(pressure) || sat>=pressure)) return true;
    const double factor=Climate::waterFactor(c,q);
    const double rate=state.separate ? q.dt*state.share/vertical::waterTime :
                      q.dt/(q.dt+vertical::waterTime);
    const double demand=rate*(factor*sat-vapour)*(1.-c.dryCover());
    if(ice>0. && demand>=ice) return true;
    // At saturation the sign can alternate each step. Only a reversal
    // that can perturb the surface by 0.1 K warrants a second solve.
    if(fabs(demand)*latentH2O<=.1*state.heat) return false;
    const double initial=state.separate ? before.glacierT : before.ground;
    return (factor*saturationPa(initial)>vapour)!=(demand>0.);
}

// A column may own several openings. A trial works on private copies
// of their reservoirs, including walls, heater charge and airflow.
struct CaveTrial {
    std::vector<CaveState> rooms;
    void start(const Climate* planet,int column) {
        rooms.clear();
        if(!planet) return;
        const auto& ids=caveCells()[column];
        rooms.reserve(ids.size());
        for(int id:ids) rooms.push_back(planet->caves[id]);
    }
    void commit(Climate* planet,int column) const {
        for(size_t j=0;j<rooms.size();++j)
            planet->caves[caveCells()[column][j]]=rooms[j];
    }
    bool rapid(const Climate* planet,int column) const {
        for(size_t j=0;j<rooms.size();++j) {
            const auto& old=planet->caves[caveCells()[column][j]];
            const auto& next=rooms[j];
            if(old.liquid()>0. || next.liquid()>0.) return true;
            for(int k=0;k<cave::rooms;++k) {
                const auto& a=old.zone[k];
                const auto& b=next.zone[k];
                // Resolve powered experiments and rapid air or frost
                // changes. Express latent heat as an air temperature.
                if(a.test.installed || fabs(a.air.t-b.air.t)>10. ||
                   fabs(a.ice()-b.ice())*latentH2O>10.*Mixture(a.air.gas).capacity)
                    return true;
            }
        }
        return false;
    }
    bool differs(const CaveTrial& fine) const {
        for(size_t j=0;j<rooms.size();++j) {
            const auto& a=rooms[j];
            const auto& b=fine.rooms[j];
            if((a.liquid()>0.)!=(b.liquid()>0.)) return true;
            for(int k=0;k<cave::rooms;++k) {
                const auto& x=a.zone[k];
                const auto& y=b.zone[k];
                if(fabs(x.air.t-y.air.t)>.5 ||
                   fabs(x.ice()-y.ice())*latentH2O>.5*Mixture(y.air.gas).capacity ||
                   (x.test.installed && fabs(x.test.patch.t-y.test.patch.t)>.5))
                    return true;
            }
        }
        return false;
    }
};

// After rejection the first half is already a complete FP64 candidate.
// Keep it, including its private cave reservoirs, and test it against
// quarters if needed. No reset, replay or GPU submission during trials.
static bool refine(const Column& before,Column& prepared,Climate::SurfaceStep state,
                   double inertia,double cosZenith,const optics::Sunlight& sw,
                   Climate* planet,int column,double origin,double duration,
                   double& step,CaveTrial& candidate,bool defer,Climate::PhaseTrace* trace) {
    auto phases=[](const Column& c) {
        return (c.dry>0.) | ((c.waterDepth()>0.)<<1) | ((c.liquid>0.)<<2);
    };
    Column coarse=prepared;
    Climate::finish(coarse,state,state.phase.solve());
    const double original=step;
    double capacity=state.heat;
    CaveTrial first,last;
    while(step>=12.) {
        if(trace) ++trace->trials;
        const double half=.5*step;
        const double time=origin+.5*(half-duration);
        first.start(planet,column);
        Column middle=before;
        Climate::Pending part;
        Climate::prepare(part,middle,state.solarFlux,half,inertia,planet,column,time,&sw,first.rooms.data());
        const double halfCapacity=part->heat;
        const bool again=half>=12. && (phaseRisk(before,middle,*part) || first.rapid(planet,column));
        Climate::finish(middle,*part,part->phase.solve());

        last.rooms=first.rooms;
        Column fine=middle;
        const auto light=optics::solve(fine,state.solarFlux,cosZenith,fine.albedo());
        Climate::prepare(part,fine,state.solarFlux,half,inertia,planet,column,time+half,&light,last.rooms.data());
        Climate::finish(fine,*part,part->phase.solve());
        // A phase in the middle may be absent from both endpoints.
        // Latent heat in J/m² catches melting at constant temperature.
        constexpr double kelvin=.1;
        if(phases(coarse)==phases(fine) &&
           (phases(middle)==phases(before) || phases(middle)==phases(fine)) &&
           fabs(coarse.skinT()-fine.skinT())<=kelvin &&
           fabs(coarse.meter.latent-fine.meter.latent)<=kelvin*capacity &&
           !candidate.differs(last)) break;

        if(trace) ++trace->retries;
        step=half;
        capacity=halfCapacity;
        coarse=middle;
        candidate.rooms.swap(first.rooms);
        if(!again) break;
    }
    // A shortened interval always has a dependent successor on CPU.
    // Leave the original final solve intact only when it can be batched.
    if(defer && step==original) return false;
    prepared=coarse;
    return true;
}

void Climate::exchange(Column& c,double solarFlux,double dt,double inertia,
                     Climate* planet,int column,double time,PhaseTrace* trace,
                     Pending* finalStep,double cosZenith) {
    // The pending incident energy can span sunrise or sunset.
    // Use the projected mean when the midpoint is already dark.
    if(planet && solarFlux>0.) {
        const Sun sun(time);
        const double geometric=grid()[column].normal.dot(sun.dir);
        cosZenith=dt<=3600. && geometric>0. ? geometric :
                  solarFlux/(planet->illumination*sun.flux);
    }
    CaveTrial candidate;
    double elapsed=0.,limitStep=dt;
    while(elapsed<dt) {
        const double left=dt-elapsed;
        double step=left;
        const auto sw=optics::solve(c,solarFlux,cosZenith,c.albedo());
        const double ice=c.ice+c.sheetMass(),t=c.skinT();
        // Estimate proximity to an event from available surface power.
        // Shorten the actual coupled step, retaining elapsed time,
        // incident energy and the same horizontal world clock.
        if(left>(c.liquid>0. ? 6. : 120.) && (ice>0. || c.liquid>0.)) {
            const double power=sw.ground*(1.-c.albedo())-ir::emissivity*ir::flux(t);
            const double stored=ice*water::fusion+c.liquid*(latentH2O-water::fusion);
            const double depth=sqrt(2.4*left/(densityIce*soil::waterCp));
            // Frost shares its surface heat capacity with the rock.
            // Exposed perennial ice has its own thermal boundary.
            const double rock=c.strata.bed[0].capacity()*soil::dz(0)/soil::width(0);
            const double shared=c.sheetMass()>0. && c.dry==0. ? 0. : rock;
            const double active=shared+soil::waterCp*std::min(ice,densityIce*depth)+water::cp*c.liquid;
            const double headroom=active*(water::melt(Mixture(c.gas).pressure())-t);
            const double accuracy=.1*rock;
            if(c.liquid>0. || (power>0. && power*left>=headroom && stored>accuracy)) {
                const double crossing=power>0. ? headroom/power : left;
                const double spent=power!=0. ? stored/fabs(power) : left;
                const double limit=c.liquid>0. ? (c.sheetMass()>0. ? 60. : 6.) : 900.;
                // Exhaustion follows warming. A short sublimation time
                // alone does not force tiny steps long before the transition.
                const double event=crossing>0. ? crossing : spent;
                const double resolution=c.liquid>0. ? 6. : 120.;
                step=std::min(left,std::max(resolution,std::min(limit,event)));
            }
        }
        // Estimate the fractional saturation-pressure response to the
        // latent heat of the local atmospheric water inventory. Once
        // it exceeds an e-fold, follow the interaction of vapour and
        // condensate on 2% increments of the vapour exchange timescale.
        // This refines time only. No mass or temperature is prescribed.
        constexpr double resolution=.02*vertical::waterTime;
        if(step>resolution) {
            const double latent=(c.gas[Vapour]+c.haze)*latentH2O;
            const double satScale=gasConstant*c.air*c.air/(gases[Vapour].molar*latentH2O);
            const double capacity=Mixture(c.gas).capacity+soil::waterCp*c.haze;
            if(latent>capacity*satScale) step=resolution;
        }
        // Only the last independent substep may be deferred. Earlier
        // phases must be committed before estimating the next duration.
        step=std::min(step,limitStep);
        const double mid=time+elapsed+.5*(step-dt);
        // At a fractional phase boundary, step can be one ulp below
        // dt-elapsed even though adding it reaches dt. Use the same
        // stopping test as the loop, including for a deferred last solve.
        const bool defer=finalStep && !trace && (step==left || elapsed+step>=dt);
        Pending now;
        auto& one=defer ? *finalStep : now;
        bool finished=false;
        if(step>=12.) {
            Column prepared=c;
            candidate.start(planet,column);
            prepare(one,prepared,solarFlux,step,inertia,planet,column,mid,&sw,candidate.rooms.data());
            if(phaseRisk(c,prepared,*one) || candidate.rapid(planet,column)) {
                const double proposed=step;
                finished=refine(c,prepared,*one,inertia,cosZenith,sw,planet,column,
                                time+elapsed,dt,step,candidate,defer,trace);
                if(step<proposed) limitStep=step;
            }
            candidate.commit(planet,column);
            c=prepared;
        } else prepare(one,c,solarFlux,step,inertia,planet,column,mid,&sw);
        if(!finished) {
            if(defer) return;
            finish(c,*one,one->phase.solve());
        } else if(defer) one.reset();
        elapsed+=step;
        limitStep=std::min(dt,limitStep*2.);
        if(trace) {
            trace->seconds+=step;
            trace->peak=std::max(trace->peak,c.liquid);
            if(ice>0. && c.waterDepth()==0. && trace->gone<0.) trace->gone=trace->seconds;
        }
    }
}

void Climate::prepare(Pending& slot,Column& c,double solarFlux,double dt,double inertia,
                       Climate* planet,int column,double time,const optics::Sunlight* lighting,
                       CaveState* trial) {
    const auto airMass=wind::masses(c);
    Mixture mix(c.gas);
    ir::Radiation lw(c,mix);
    const auto rocks=c.footprint();
    const double albedo=c.albedo(rocks);
    const auto sw=lighting ? *lighting : optics::solve(c,solarFlux,1.,albedo);
    lw.downward(c,dt,&sw.heating);
    for(int j=0;j<layerCount;++j) {
        auto& l=c.layers[j];
        l.temperature+=dt*(lw.heating[j]+sw.heating[j])/l.capacity();
    }
    const double shortwave=sw.ground;
    const double reflected=sw.reflected;
    const double solar=shortwave*(1.-albedo);
    const double absorbed=solar-soil::drive(c,solar,dt);
    const auto medium=c.medium(inertia);
    double openings=rocks.area,undergroundIR=0.,redirected=0.;
    if(planet && !caveCells()[column].empty()) {
        const auto& cell=grid()[column];
        const Sun sun(time);
        const Sky sky(sun);

        for(int id:caveCells()[column]) {
            const auto& geom=caverns()[id];
            const auto& plan=cave::plans()[id];
            cave::Outside env(c,cell,plan.elevation);
            cave::LightBudget beam(plan,geom,sun,sky,solarFlux>0. && shortwave>0. ?
                planet->illumination*(sw.direct/solarFlux)*(absorbed/shortwave) : 0.);
            // The illuminated portion of this cell cannot supply more
            // than the absorbed shortwave energy still unallocated.
            const double available=std::max(0.,(absorbed-shortwave*rocks.absorptance)*cell.area-redirected);
            if(beam.power>available) {
                for(auto& q:beam.watts) q*=available/beam.power;
                beam.power=available;
            }
            openings+=plan.mouth/cell.area;
            redirected+=beam.power;
            auto& current=trial ? *trial++ : planet->caves[id];
            undergroundIR+=current.exchange(plan,c,env,beam,lw.toGround(),dt,medium)/cell.area;
            env.commit(c);
        }
        redirected/=cell.area;
        mix=Mixture(c.gas);
    }

    const double lower=.56*sqrt(mix.pressure()/610.);
    undergroundIR+=soil::stones(c,medium,shortwave,lw.down,lower,dt);
    // The CO2 mantle is continuous. Once it is gone, expose separate
    // water-ice and rock boundaries to radiation and gas exchange.
    const bool separate=c.sheetMass()>0. && c.fraction>0. && c.dry==0.;
    const double share=separate ? c.meltArea() : 0.;
    const double patch=share*(1.-openings);
    const double bare=(1.-openings)-patch;
    const double light=std::max(0.,absorbed-redirected-shortwave*rocks.absorptance);
    const double iceLight=light*(.49*share)/(.49*share+.78*(1.-share));
    if(separate)
        undergroundIR+=hydro::glacier(c,patch,iceLight+patch*lw.toGround(),lower,medium.heat[0],dt);
    const double incoming=bare*lw.toGround()+light-iceLight;
    wind::couple(c,airMass);
    slot.emplace(c,medium,lw,mix,dt,lower*(1.-share),solarFlux,reflected,
                 undergroundIR,bare,incoming,separate,share);
    slot->solarAir=sw.air;
}

double Climate::waterFactor(const Column& c,const co2::Equation& phase) {
    return Mixture(c.layers.front().gas).moles*gases[Vapour].molar/(phase.mass*gravity);
}

void Climate::pack(const Column& c,const SurfaceStep& state,co2::Input& v) {
    state.phase.pack(v);
    v.surface=float(c.ground);
    v.vapour=float(c.layers.front().gas[Vapour]);
    v.kgPerPa=float(waterFactor(c,state.phase));
    v.cover=float(c.dryCover());
    v.frost=float(c.ice); v.sheet=float(c.sheetMass());
    v.fraction=float(c.fraction); v.bound=float(c.bound);
    v.extraIR=float(state.undergroundIR);
    v.conduct=float(state.transport.surface);
    v.reference=float(state.transport.reference);
    for(int b=0;b<ir::bands;++b) v.beam[b]=float(state.lw.beam[b]);
    for(int j=0;j<layerCount;++j) {
        v.cloudIce[j]=float(state.lw.cloudIce[j]);
        v.cloudDrops[j]=float(state.lw.cloudDrops[j]);
        v.offset[j]=float(state.transport.offset[j]);
        v.link[j]=float(state.transport.slope[j]);
        v.capacity[j]=float(c.layers[j].capacity());
        for(int b=0;b<ir::bands;++b)
            v.absorb[j*ir::bands+b]=float(state.lw.gasAbsorb[j][b]);
    }
}

Climate::Solution Climate::surface(const Column& c,const co2::Equation& q,double moved,
                        bool separate,double share,bool* complex) {
    const double next=q.temperature(c.ground,moved*latentCO2);
    const double pressure=q.mass*gravity-gravity*moved;
    const double factor=waterFactor(c,q);
    const double vapour=c.layers.front().gas[Vapour];
    const bool phases=separate || c.liquid>0. ||
        (c.ice>0. && (next>=water::melt(pressure) || saturationPa(next)>=pressure));
    if(complex) *complex=phases;
    const auto waterFlux=phases ? vertical::SurfaceWater{0.,
        vertical::adsorb(c.bound,vapour,factor*saturationPa(next),1.-(1.-share)*(1.-c.dryCover()),q.dt)}
        : vertical::surfaceWater(c,vapour,factor,next,q.derivative(next),q.dt);
    return {q.temperature(next,moved*latentCO2+waterFlux.total()*latentH2O),waterFlux};
}

bool Climate::accept(const Column& c,const SurfaceStep& state,double moved,
                   const co2::Result& r,Solution& solved,double& space) {
    const auto& q=state.phase;
    constexpr double maxK=.00025,maxFlux=.001,maxWater=1.e-7;
    if(!r.valid() || state.separate || c.liquid>0. ||
       r.dryT<water::coldLimit || r.surface<water::coldLimit ||
       r.dryT>=water::critical || r.surface>=water::critical || r.space<0 ||
       fabs(q.cost(r.dryT)-moved*latentCO2)>maxK*q.derivative(r.dryT) ||
       fabs(q.cost(r.surface)-moved*latentCO2-(double(r.frost)+r.bound)*latentH2O)>
           maxK*q.derivative(r.surface)) return false;
    bool phases=false;
    solved=surface(c,q,moved,false,0.,&phases);
    if(phases) return false;
    const auto& w=solved.water;
    const double t=solved.temperature;
    if(!(fabs(t-r.surface)<=maxK && fabs(w.frost-r.frost)<=maxWater &&
         fabs(w.bound-r.bound)<=maxWater && w.frost>=-c.ice-c.sheetMass() &&
         w.bound>=-c.bound && w.total()<=c.layers.front().gas[Vapour])) return false;
    const double outgoing=state.undergroundIR+q.radiating*ir::flux(t);
    const double sensible=state.transport.surface*(t-state.transport.reference);
    if(fabs(r.outgoing-outgoing)>maxFlux || fabs(r.sensible-sensible)>maxFlux) return false;

    // Start at the surface and subtract each layer's actual FP64 heat
    // gain. The remaining beam, including the transparent tail, escapes.
    // Compare with the independent spectral sum returned by the shader.
    space=outgoing+(1.-ir::emissivity)*state.lw.down;
    double air=t;
    for(int j=0;j<layerCount;++j) {
        air=state.transport.offset[j]+state.transport.slope[j]*air;
        const double net=r.heating[j];
        if(net < -ir::flux(air)-maxFlux || net>space+maxFlux ||
           air+net*q.dt/c.layers[j].capacity()<=0.) return false;
        space-=net;
    }
    return space>=0. && fabs(space-r.space)<=maxFlux;
}

bool Climate::finish(Column& c,SurfaceStep& state,double moved,const co2::Result* estimate) {
    auto& lw=state.lw;
    auto& base=c.layers.front();
    const auto& phase=state.phase;
    const double dt=phase.dt;
    Solution solved{};
    double space=0.;
    bool used=estimate && accept(c,state,moved,*estimate,solved,space);
    bool phases=false;
    const bool separate=state.separate;
    const double pressure=phase.mass*gravity-gravity*moved;
    if(!used) solved=surface(c,phase,moved,separate,state.share,&phases);
    const auto& waterFlux=solved.water;
    const double next=solved.temperature;
    const double eroded=fmax(0.,-waterFlux.frost-c.ice);
    const double oldDry=c.dry/densityCO2,oldWater=c.waterDepth();
    const double latent=moved*latentCO2+waterFlux.total()*latentH2O;
    state.substrate.finish(c.subsurface,state.ground.finish(c,next));
    state.transport.finish(c.layers,next);
    const auto downHeat=lw.heating;
    // A small error in the sum of the fluxes does not bound the heat
    // of a thin layer. Correct each layer before it emits into the next.
    used=lw.upward(c,state.undergroundIR+phase.radiating*ir::flux(next),dt,
                   used ? estimate->heating : nullptr);
    for(int j=0;j<layerCount;++j) {
        auto& l=c.layers[j];
        l.temperature+=dt*(lw.heating[j]-downHeat[j])/l.capacity();
    }
    c.ground=next;
    if(!separate) c.poolT=next;
    c.core+=(next-c.core)*dt/(dt+50.*year);
    c.loss=fmin(c.bulk,c.loss+eroded);
    c.ice=fmax(0.,c.ice+waterFlux.frost);
    c.bound+=waterFlux.bound;
    const double oldAir=base.temperature;
    if(waterFlux.bound>0.) c.boundT+=(oldAir-c.boundT)*waterFlux.bound/c.bound;
    base.gas[Vapour]-=waterFlux.total();
    if(waterFlux.bound<0.) base.temperature+=soil::waterCp*waterFlux.bound*(oldAir-c.boundT)/base.capacity();
    if(c.bound>0.) soil::Reservoir{c.boundT,c.bound*soil::waterCp}.exchange({c.ground,state.heat},1.,dt);
    const double lost=c.frost.water.resize(oldWater,c.waterDepth(),oldAir);
    if(waterFlux.frost<0.) base.temperature+=soil::waterCp*
        (lost*densityIce+waterFlux.frost*oldAir)/base.capacity();
    c.dry+=moved;
    double dryT=0.;
    if(moved>0.) {
        double rest=moved;
        for(auto& l:c.layers) {
            const double amount=fmin(rest,l.gas[CO2]);
            dryT+=amount*l.temperature;
            l.gas[CO2]-=amount;
            rest-=amount;
            if(rest<=0.) break;
        }
        dryT/=moved;
    }
    const double removed=c.frost.co2.resize(oldDry,c.dry/densityCO2,moved>0. ? dryT : oldAir);
    if(moved<0.) {
        base.gas[CO2]-=moved;
        base.temperature+=gases[CO2].cp*(removed*densityCO2+moved*base.temperature)/base.capacity();
    }
    auto& ledger=c.meter;
    ledger.seconds+=dt;
    ledger.solar+=dt*state.solarFlux;
    ledger.solarAir+=dt*state.solarAir;
    ledger.reflected+=dt*state.reflected;
    ledger.outgoing+=dt*lw.space;
    ledger.latent+=latent;
    ledger.deposit+=fmax(0.,waterFlux.frost);
    ledger.sublime+=fmax(0.,-waterFlux.frost);
    ledger.dryIn+=fmax(0.,moved);
    ledger.dryOut+=fmax(0.,-moved);
    c.gas[CO2]-=moved;
    c.gas[Vapour]-=waterFlux.total();
    if(phases || (c.ice>0. && (c.ground>=water::melt(pressure) ||
        *std::max_element(c.frost.water.t.begin(),c.frost.water.t.end())>=water::melt(pressure))))
        hydro::surface(c,dt,state.heat,separate);
    soil::diffuse(c,Mixture(c.gas).pressure(),dt);
    wind::couple(c,state.airMass);
    vertical::remap(c.layers,c.wind.data());
    vertical::clouds(c,dt);
    vertical::equilibrate(c,true);
    return used;
}

} // namespace mars
