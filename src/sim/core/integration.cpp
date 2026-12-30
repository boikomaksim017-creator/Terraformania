#include "world.hpp"

namespace mars {
DriveResult World::apply(DriveCommand command) {
    const int i=command.cell;
    if(i<0 || i>=cellCount || command.edge<0 || command.edge>=soil::beds-1)
        return {ticks,false,false};
    auto& c=climate.cells[i];
    // Close only the accumulated interval before changing the load.
    if(c.pending>0.) {
        Climate::exchange(c,c.sunlight/c.pending,c.pending,grid()[i].inertia,&climate,i,
                          seconds()-.5*c.pending,climate.gradient(i));
        c.observe(c.nearAir,false);
        c.pending=c.sunlight=0.;
    }
    c.strata.drive^=1u<<command.edge;
    return {ticks,true,(c.strata.drive&(1u<<command.edge))!=0};
}

// A liquid reservoir couples the local phase problem to vapour and
// transport. Advance all reservoirs on the same detailed clock until
// the last liquid has disappeared. No temperature or mass cut-off.
static bool hasLiquid(const Climate& climate) {
    for(const auto& c:climate.cells) {
        if(c.liquid>0.) return true;
        for(const auto& b:c.strata.bed) if(b.liquid>0.) return true;
        for(const auto& l:c.layers) if(l.drops>0.) return true;
    }
    for(const auto& cave:climate.caves) if(cave.liquid()>0.) return true;
    return false;
}

uint64_t World::integratePart(uint64_t steps,bool seasonal,Climate::Hybrid* hybrid) {
    if(!steps) return 0;
    auto plan=StepPlan::choose(steps,seasonal);
    if(plan.grouped) {
        // Intercepted beam divided by the area of a sphere. When even
        // this global mean can support melting on a black surface, a
        // local warm front may precede the first recorded liquid. Keep
        // inter-column vapour exchange on the same clock as the surface.
        const double mean=.25*climate.illumination*Sun(seconds()+3.*plan.ticks).flux;
        if(mean>=ir::flux(water::triple) || hasLiquid(climate))
            plan=StepPlan::choose(steps,false);
    }
    const auto n=plan.ticks;
    climate.advance(seconds()+double(n)*3.,double(n)*6.,plan.grouped,hybrid);
    co2Active=hybrid ? hybrid->active : 0;
    co2Accepted=hybrid ? hybrid->accepted : 0;
    const auto priorSol=uint64_t(seconds()/solSeconds);
    ticks+=n;
    if(uint64_t(seconds()/solSeconds)!=priorSol)
        climate.sheet.advance(climate.cells,solSeconds);
    if(seconds()-climate.archive.recent.last()[stats::Time]>=solSeconds/96.)
        climate.log(seconds());
    return n;
}

uint64_t World::nextSeasonTick() const {
    const auto ls=Sun(seconds()).ls;
    const double goal=seasonTime(double((int(ls/(tau*.25))+1)%4)*tau*.25);
    double dt=goal-fmod(seconds(),year);
    if(dt<.001) dt+=year;
    return ticks+uint64_t(ceil(dt/6.));
}

} // namespace mars
