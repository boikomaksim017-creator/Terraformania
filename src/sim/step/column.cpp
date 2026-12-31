#include "climate.hpp"
#ifdef _MSC_VER
#include <execution>
#endif

namespace mars {
// Precompute only a full sweep. Short staggered steps retain the CPU
// path and do not transfer the inactive portion of the planet.
void Climate::Hybrid::prepareOptics(const std::vector<Column>& cells,uint64_t ticks) {
    opticalCount=opticalBytes=0;
    opticalTimes={};
    if(!work || ticks<20 || opticalStatus!=co2::Status::ready) return;
    if(!optics) optics.reset(new(std::nothrow) OpticalScratch);
    if(!optics) { opticalStatus=co2::Status::memory; return; }
    auto& packet=*optics;
#ifdef _MSC_VER
    std::for_each(std::execution::par,cells.begin(),cells.end(),[&](const Column& c) {
        ir::packOptics(c,packet.input[&c-cells.data()]);
    });
#else
#ifdef _OPENMP
#pragma omp parallel for schedule(static)
#endif
    for(int i=0;i<cellCount;++i) ir::packOptics(cells[i],packet.input[i]);
#endif
    opticalStatus=backend.optics(packet.input,packet.depth,cellCount,opticalTimes);
    if(opticalStatus==co2::Status::ready) {
        opticalBytes=sizeof(OpticalScratch)+16; // structured arrays and count
        // Check a rotating reference column against the ordered FP64
        // sweep and reject the entire buffer on any nonphysical value.
        const auto i=batches%cellCount;
        const auto& c=cells[i];
        if(packet.depth[i]!=ir::absorption(c,Mixture(c.gas))) opticalStatus=co2::Status::invalid;
        for(const auto& depth:packet.depth) for(const auto& layer:depth)
            for(double value:layer)
                if(!(value>=0.) || !std::isfinite(value)) opticalStatus=co2::Status::invalid;
    }
    if(opticalStatus==co2::Status::ready) opticalCount=cellCount;
    else {
        optics.reset();
        // Loss before the first exchange leaves the planet untouched.
        // Compilation, validation or allocation failure is local to this
        // optional acceleration path. A lost device also disables FP32.
        if(opticalStatus==co2::Status::device) {
            status=opticalStatus;
            work.reset();
            winds.scratch.reset();
        }
    }
}

void Climate::exchange(Column& c,double solarFlux,double dt,double inertia,
                     Climate* planet,int column,double time,PhaseTrace* trace,
                     Pending* finalStep,double cosZenith,const Sun* light,const ir::Slabs* optical) {
    // The pending incident energy can span sunrise/sunset. Grouped
    // columns use the projected mean; eclipse loss changes flux only.
    if(planet && solarFlux>0.) {
        const Sun sun=light && light->time==time ? *light : Sun(time);
        const double geometric=grid()[column].normal.dot(sun.dir);
        cosZenith=dt<=3600. && geometric>0. ? geometric :
                  solarFlux/(planet->illumination*sun.flux);
    }
    double elapsed=0.;
    while(elapsed<dt) {
        const double left=dt-elapsed;
        double step=left;
        const optics::Lighting lighting(c,solarFlux,cosZenith);
        const double ice=c.ice+c.sheetMass(),t=c.skinT();
        // Estimate proximity to an event from available surface power.
        // Shorten the actual coupled step, retaining elapsed time,
        // incident energy and the same horizontal world clock.
        if(left>(c.liquid>0. ? 6. : 120.) && (ice>0. || c.liquid>0.)) {
            const double power=lighting.solar.ground*(1.-lighting.albedo)-ir::emissivity*ir::flux(t);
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
        const double mid=time+elapsed+.5*(step-dt);
        if(finalStep && !trace && step==left) {
            prepare(*finalStep,c,solarFlux,step,inertia,planet,column,mid,&lighting,optical);
            return;
        }
        Pending one;
        prepare(one,c,solarFlux,step,inertia,planet,column,mid,&lighting,optical);
        optical=nullptr; // Every subsequent substep has new gas paths.
        finish(c,*one,one->phase.solve());
        elapsed+=step;
        if(trace) {
            trace->seconds+=step;
            trace->peak=std::max(trace->peak,c.liquid);
            if(ice>0. && c.waterDepth()==0. && trace->gone<0.) trace->gone=trace->seconds;
        }
    }
}

void Climate::prepare(Pending& slot,Column& c,double solarFlux,double dt,double inertia,
                       Climate* planet,int column,double time,const optics::Lighting* lighting,
                       const ir::Slabs* optical) {
    const auto airMass=wind::masses(c);
    Mixture mix(c.gas);
    ir::Radiation lw(c,mix,optical);
    std::optional<optics::Lighting> local;
    if(!lighting) lighting=&local.emplace(c,solarFlux,1.);
    const auto& rocks=lighting->rocks;
    const double albedo=lighting->albedo;
    const auto& sw=lighting->solar;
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
            undergroundIR+=planet->caves[id].exchange(plan,c,env,beam,lw.toGround(),dt,medium)/cell.area;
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
