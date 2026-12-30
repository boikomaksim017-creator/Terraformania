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

// Only the worker touches a candidate's mutable fields. Readers see the
// last committed world until acceptJump. Cancelling detaches the candidate,
// including when a device dispatch is still in flight.
class Simulation {
    using Clock=std::chrono::steady_clock;
    static constexpr auto interval=std::chrono::milliseconds(100);
    mutable std::mutex guard;
    std::condition_variable changed;
    World world;
    std::shared_ptr<World> candidate;
    JumpProgress progress;
    bool stopping=false;
    uint64_t revision=0,generation=1;
    double stepMs=0;
    Clock::time_point lastTick=Clock::now();
    Climate::Hybrid* hybrid;
    co2::Status status;
    bool executing=false;
    std::thread worker;

    void reschedule() {
        lastTick=Clock::now();
        ++revision;
        changed.notify_all();
    }
    JumpProgress begin(CalendarPlan plan);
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
        std::lock_guard<std::mutex> lock(guard);
        return begin(CalendarPlan::next(world,d));
    }
    JumpProgress request(CalendarPlan plan) {
        std::lock_guard<std::mutex> lock(guard);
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
    struct Sample { double seconds,ms; bool paused; int speed; double display; co2::Status status; unsigned active,accepted; };
    struct Frame {
        friend class Simulation;
    private:
        Climate data;
        uint64_t generation=0;
        Sample time{};
    public:
        const Climate& climate() const { return data; }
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
    // Reuse the reader-owned buffers when the world has not advanced.
    bool readFrame(Frame& out) const;
};
} // namespace mars
