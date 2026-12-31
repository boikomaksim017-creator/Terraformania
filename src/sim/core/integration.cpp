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
                          seconds()-.5*c.pending);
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

// Integrate max(0, sin(lat) sin(dec) + cos(lat) cos(dec) cos(h))
// analytically over a rotation. Freeze the orbit at the step midpoint.
// This upper estimate ignores eclipse, reflection and attenuation.
// A warm latitude can exchange vapour with other columns even when
// the global mean flux is small. Only the time mesh depends on it.
static bool warmLatitude(const Sun& sun,double scale) {
    const double cosDeclination=cos(sun.declination);
    const double limit=ir::flux(water::triple);
    for(int y=0;y<gridH;++y) {
        const double z=grid()[y*gridW].normal.z;
        const double a=z*sun.dir.z;
        const double b=sqrt(1.-z*z)*cosDeclination;
        const double sunset=acos(clamp(-a/b,-1.,1.));
        const double mean=scale*sun.flux*(sunset*a+sin(sunset)*b)*2./tau;
        if(mean>=limit) return true;
    }
    return false;
}

uint64_t World::integratePart(uint64_t steps,bool seasonal,Climate::Hybrid* hybrid) {
    StageTimer clock;
    timing={};
    if(!steps) return 0;
    auto plan=StepPlan::choose(steps,seasonal);
    if(plan.grouped) {
        if(warmLatitude(Sun(seconds()+3.*plan.ticks),climate.illumination) || hasLiquid(climate))
            plan=StepPlan::choose(steps,false);
    }
    const auto n=plan.ticks;
    timing.ticks=n;
    timing.steps=1;
    timing.grouped=plan.grouped;
    timing.plan=clock.lap();
    climate.advance(seconds()+double(n)*3.,double(n)*6.,plan.grouped,hybrid,&timing);
    clock.lap();
    co2Active=hybrid ? hybrid->active : 0;
    co2Accepted=hybrid ? hybrid->accepted : 0;
    const auto priorSol=uint64_t(seconds()/solSeconds);
    ticks+=n;
    if(uint64_t(seconds()/solSeconds)!=priorSol) {
        climate.sheet.advance(climate.cells,solSeconds);
        timing.ice=clock.lap();
    }
    if(seconds()-climate.archive.recent.last()[stats::Time]>=solSeconds/96.) {
        clock.lap();
        climate.log(seconds());
        timing.history=clock.lap();
    }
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
