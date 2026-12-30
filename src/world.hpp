#pragma once
#include "climate.hpp"
#include <cstdint>

namespace mars {
// The numerical horizon is fixed when an integration is requested. Display
// ticks, cancellation checks and scheduling never subdivide this horizon.
struct StepPlan {
    uint64_t ticks;
    bool meanLight;
    static constexpr StepPlan choose(uint64_t left,bool seasonal) {
        constexpr uint64_t solTicks=uint64_t(solSeconds/6.);
        const bool mean=seasonal && left>3*solTicks;
        return {mean ? solTicks/3 : (left<600 ? left : 600),mean};
    }
};
struct DriveCommand {
    int cell,edge;
    static DriveCommand at(Vec p,int edge) { return {cellIndex(p.longitude(),p.latitude()),edge}; }
};
struct DriveResult {
    uint64_t tick;
    bool accepted,enabled;
};

struct World {
    static constexpr double sol=solSeconds;
    static constexpr int strides[]={1,10,60,600};
    uint64_t ticks=0;
    bool paused=false;
    int speed=0;
    Climate climate;
    unsigned co2Active=0,co2Accepted=0; // diagnostics only
    double seconds() const { return double(ticks)*6.; }
    DriveResult apply(DriveCommand command) {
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
    uint64_t integratePart(uint64_t steps,bool seasonal,Climate::Hybrid* hybrid=nullptr) {
        if(!steps) return 0;
        const auto plan=StepPlan::choose(steps,seasonal);
        const auto n=plan.ticks;
        const bool average=plan.meanLight;
        climate.advance(seconds()+double(n)*3.,double(n)*6.,average,hybrid);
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
    void integrate(uint64_t steps,bool seasonal=false,Climate::Hybrid* hybrid=nullptr) {
        while(steps) steps-=integratePart(steps,seasonal,hybrid);
    }
    void advance(Climate::Hybrid* hybrid=nullptr) {
        if(!paused) integrate(strides[speed],false,hybrid);
    }
    uint64_t nextSeasonTick() const {
        const auto ls=Sun(seconds()).ls;
        const double goal=seasonTime(double((int(ls/(tau*.25))+1)%4)*tau*.25);
        double dt=goal-fmod(seconds(),year);
        if(dt<.001) dt+=year;
        return ticks+uint64_t(ceil(dt/6.));
    }
    void nextSeason(Climate::Hybrid* hybrid=nullptr) {
        integrate(nextSeasonTick()-ticks,true,hybrid);
    }
};
} // namespace mars
