#pragma once
#include "../step/climate.hpp"
#include <cstdint>

namespace mars {
// The numerical horizon is fixed when an integration is requested. Display
// ticks, cancellation checks and scheduling never subdivide this horizon.
struct StepPlan {
    uint64_t ticks;
    bool grouped;
    static constexpr StepPlan choose(uint64_t left,bool seasonal) {
        constexpr uint64_t solTicks=uint64_t(solSeconds/6.);
        // Group whole hours so the insolation quadrature stays on
        // the detailed clock. Liquid and local phase risks refine this.
        const bool group=seasonal && left>3*solTicks;
        return {group ? 4*600 : (left<600 ? left : 600),group};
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
    StepTimes timing; // Last completed operation, outside the save format.
    unsigned co2Active=0,co2Accepted=0; // diagnostics only
    double seconds() const { return double(ticks)*6.; }
    DriveResult apply(DriveCommand command);
    uint64_t integratePart(uint64_t steps,bool seasonal,Climate::Hybrid* hybrid=nullptr);
    void integrate(uint64_t steps,bool seasonal=false,Climate::Hybrid* hybrid=nullptr) {
        StepTimes totals;
        while(steps) {
            steps-=integratePart(steps,seasonal,hybrid);
            totals.add(timing);
        }
        timing=totals;
    }
    void advance(Climate::Hybrid* hybrid=nullptr) {
        if(!paused) integrate(strides[speed],false,hybrid);
    }
    uint64_t nextSeasonTick() const;
    void nextSeason(Climate::Hybrid* hybrid=nullptr) {
        integrate(nextSeasonTick()-ticks,true,hybrid);
    }
};
} // namespace mars
