#pragma once
#include "../sim/core/world.hpp"
#include <chrono>
#include <condition_variable>
#include <memory>
#include <mutex>
#include <thread>

namespace mars {
struct JumpProgress {
    uint64_t first=0,goal=0,completed=0;
    StepTimes timing{};
    bool ready() const { return goal>first && completed==goal; }
    double percent() const { return goal>first ? 100.*double(completed-first)/double(goal-first) : 0.; }
};
enum class Destination { season,phobos,deimos,impact };
struct CalendarPlan {
    uint64_t goal;
    bool pauseAtEnd;
    static CalendarPlan next(const World& world,Destination d) {
        if(d==Destination::season) return {world.nextSeasonTick(),false};
        if(d==Destination::impact) return {Impact::when(Impact::countAt(world.ticks)),true};
        return {nextTransit(world.ticks,d==Destination::phobos ? 0 : 1),true};
    }
};

// Readers pin a complete version. Only a writer may reuse its storage,
// after the last reader releases it. Calendar candidates remain private
// until acceptJump, even if a cancelled dispatch is still in flight.
class Simulation {
    using Clock=std::chrono::steady_clock;
    static constexpr auto interval=std::chrono::milliseconds(100);
    mutable std::mutex guard;
    std::condition_variable changed;
    std::shared_ptr<World> world=std::make_shared<World>(),spare;
    std::shared_ptr<World> candidate;
    JumpProgress progress;
    bool stopping=false;
    uint64_t revision=0,generation=1;
    double stepMs=0;
    Clock::time_point lastTick=Clock::now();
    Climate::Hybrid* hybrid;
    co2::Status status;
    bool executing=false,advancing=false;
    unsigned waitingCommands=0;
    std::thread worker;

    void reschedule() {
        lastTick=Clock::now();
        ++revision;
        changed.notify_all();
    }
    JumpProgress begin(CalendarPlan plan);
    std::unique_lock<std::mutex> commandLock(bool usesBackend=false);
    void prepareSpare(const World& from);
    void advance(std::unique_lock<std::mutex>& lock,uint64_t manualTicks=0);
    void run();
public:
    explicit Simulation(Climate::Hybrid* device=nullptr):hybrid(device),
        status(device ? device->status : co2::Status::unavailable),worker([this]{run();}) {}
    ~Simulation() {
        { std::lock_guard<std::mutex> lock(guard); stopping=true; }
        changed.notify_all();
        worker.join();
    }
    void restore(const World& from);
    JumpProgress request(Destination d) {
        auto lock=commandLock();
        return begin(CalendarPlan::next(*world,d));
    }
    JumpProgress request(CalendarPlan plan) {
        auto lock=commandLock();
        return begin(plan);
    }
    JumpProgress poll() const {
        std::lock_guard<std::mutex> lock(guard);
        return progress;
    }
    bool acceptJump();
    void cancelJump();
    DriveResult submit(DriveCommand command);
    void togglePause();
    void speed(int value);
    void step(bool quarterSol);
    void snapshot(World& out) const;
    struct Sample { double seconds,ms; bool paused; int speed; double display; co2::Status status; unsigned active,accepted; StepTimes timing; };
    struct Frame {
        friend class Simulation;
    private:
        std::shared_ptr<const World> data;
        uint64_t generation=0;
        Sample time{};
    public:
        const Climate& climate() const { return data->climate; }
        const Sample& info() const { return time; }
        uint64_t version() const { return generation; }
    };
private:
    Sample sampleLocked() const;
public:
    Sample sample() const {
        std::lock_guard<std::mutex> lock(guard);
        return sampleLocked();
    }
    // One lock for the physical version, the display clock and diagnostics.
    // Call before accessing climate(). A retained frame keeps its climate
    // valid across subsequent ticks, commands, jumps and restores.
    bool readFrame(Frame& out) const;
};
} // namespace mars
