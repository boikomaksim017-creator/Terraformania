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

// The glacier update changes surface inventories across many columns.
// On the first full-hour step starting in each sol's first hour (also
// at cold start), measure the splitting error including real winds and
// ventilation. The two independent FP64 trials never touch the archive,
// clock, GPU workspace, or the authoritative reservoirs.
static bool splitHour(const Climate& source,double start) {
    Climate full=source,half=source;
    full.advance(start+1800.,3600.);
    half.advance(start+900.,1800.);
    half.advance(start+2700.,1800.);
    const auto a=full.budget(),b=half.budget();
    auto outside=[](double x,double y,double relative) {
        return !(fabs(x-y)<=relative*std::max(1.,fabs(y)));
    };
    if(outside(a.meanPressure(),b.meanPressure(),.001) ||
       outside(a.caveIce,b.caveIce,.02) || (a.liquid()>0.)!=(b.liquid()>0.)) return true;
    for(int p=0;p<2;++p)
        if(outside(a.cap[p],b.cap[p],.01) || outside(a.waterCap[p],b.waterCap[p],.01))
            return true;
    double delta=0.;
    for(int i=0;i<cellCount;++i)
        delta+=grid()[i].area*fabs(full.cells[i].skinT()-half.cells[i].skinT());
    if(!(delta<=.1*planetArea)) return true;
    for(int i=0;i<caveCount;++i) for(int j=0;j<cave::rooms;++j) {
        const auto& x=full.caves[i].zone[j];
        const auto& y=half.caves[i].zone[j];
        if(!(fabs(x.air.t-y.air.t)<=.5)) return true;
    }
    return false;
}

uint64_t World::integratePart(uint64_t steps,bool seasonal,Climate::Hybrid* hybrid) {
    if(!steps) return 0;
    const auto plan=StepPlan::choose(steps,seasonal);
    uint64_t done=0;
    while(done<plan.ticks) {
        // Cross a sol only on its first representable tick. Never carry
        // old surface inventories over the glacier update into a new hour.
        const auto solIndex=StepPlan::solAt(ticks);
        const auto boundary=StepPlan::firstTick(solIndex+1);
        const auto n=std::min({uint64_t(600),plan.ticks-done,boundary-ticks});
        const double mid=seconds()+double(n)*3.;
        const bool stop=plan.grouped && (warmLatitude(Sun(mid),climate.illumination) || hasLiquid(climate));
        if(done && stop) break;
        const auto first=StepPlan::firstTick(solIndex);
        const auto stride=n==600 && ticks-first<600 && splitHour(climate,seconds()) ? n/2 : n;
        // Repeat only the chosen plan on the live world. Both accepted
        // halves have their normal observations and GPU failure handling.
        for(uint64_t j=0;j<n;j+=stride) {
            climate.advance(seconds()+double(stride)*3.,double(stride)*6.,hybrid);
            co2Active=hybrid ? hybrid->active : 0;
            co2Accepted=hybrid ? hybrid->accepted : 0;
            ticks+=stride;
            done+=stride;
            if(ticks==boundary) climate.sheet.advance(climate.cells,solSeconds);
            if(seconds()-climate.archive.recent.last()[stats::Time]>=solSeconds/96.)
                climate.log(seconds());
        }
        if(stop || ticks==boundary) break;
    }
    return done;
}

uint64_t World::nextSeasonTick() const {
    const auto ls=Sun(seconds()).ls;
    const double goal=seasonTime(double((int(ls/(tau*.25))+1)%4)*tau*.25);
    double dt=goal-fmod(seconds(),year);
    if(dt<.001) dt+=year;
    return ticks+uint64_t(ceil(dt/6.));
}

} // namespace mars
