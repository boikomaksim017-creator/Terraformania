#pragma once
#include "../step/climate.hpp"
#include <cstdint>

namespace mars {
// The numerical horizon is fixed when an integration is requested. Display
// ticks, cancellation checks and scheduling never subdivide this horizon.
struct StepPlan {
    uint64_t ticks;
    bool grouped;
    // 500 sols end on an exact tick. Floating point division there
    // can report the previous sol and schedule a zero-length step.
    static constexpr uint64_t solMillis=uint64_t(solSeconds*1000.+.5);
    static constexpr uint64_t solAt(uint64_t tick) { return tick*6000/solMillis; }
    static constexpr uint64_t firstTick(uint64_t sol) { return (sol*solMillis+5999)/6000; }
    static constexpr StepPlan choose(uint64_t left,bool seasonal) {
        constexpr uint64_t solTicks=uint64_t(solSeconds/6.);
        // Batch calendar work between polls. Every hour inside a
        // batch still has its own forcing, circulation and diagnostics.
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
    unsigned co2Active=0,co2Accepted=0; // diagnostics only
    double seconds() const { return double(ticks)*6.; }
    DriveResult apply(DriveCommand command);
    uint64_t integratePart(uint64_t steps,bool seasonal,Climate::Hybrid* hybrid=nullptr);
    void integrate(uint64_t steps,bool seasonal=false,Climate::Hybrid* hybrid=nullptr) {
        while(steps) steps-=integratePart(steps,seasonal,hybrid);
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
