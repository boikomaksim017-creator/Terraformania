#pragma once
#include <chrono>
#include <cstdint>

namespace mars {
// Elapsed wall time in ms. Never serialized or used for scheduling physics.
// Stages are disjoint. Device waits are included in their owning stage.
struct StepTimes {
    double plan=0.,light=0.,columns=0.,wind=0.,escape=0.,ice=0.,history=0.;
    uint64_t ticks=0,steps=0,grouped=0,transfers=0,windGPU=0,opticsGPU=0;
    double total() const { return plan+light+columns+wind+escape+ice+history; }
    void add(const StepTimes& x) {
        plan+=x.plan; light+=x.light; columns+=x.columns; wind+=x.wind;
        escape+=x.escape; ice+=x.ice; history+=x.history; ticks+=x.ticks;
        steps+=x.steps; grouped+=x.grouped; transfers+=x.transfers;
        windGPU+=x.windGPU; opticsGPU+=x.opticsGPU;
    }
};
class StageTimer {
    using Clock=std::chrono::steady_clock;
    Clock::time_point start=Clock::now();
public:
    double lap() {
        const auto now=Clock::now();
        const auto duration=std::chrono::duration<double,std::milli>(now-start);
        start=now;
        return duration.count();
    }
};
} // namespace mars
