#pragma once
#include "world.hpp"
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
    JumpProgress begin(CalendarPlan plan) {
        if(candidate || plan.goal<=world.ticks) return {};
        candidate=std::make_shared<World>(world);
        if(plan.pauseAtEnd) candidate->paused=true;
        progress={world.ticks,plan.goal,world.ticks};
        reschedule();
        return progress;
    }
    void run() {
        std::unique_lock<std::mutex> lock(guard);
        auto next=Clock::now()+interval;
        while(!stopping) {
            const auto prior=revision;
            if(candidate && !progress.ready()) {
                auto pending=candidate;
                const auto left=progress.goal-progress.completed;
                executing=true;
                lock.unlock();
                pending->integratePart(left,true,hybrid);
                lock.lock();
                executing=false;
                if(hybrid) status=hybrid->status;
                if(pending==candidate) progress.completed=pending->ticks;
                else next=lastTick+interval;
                changed.notify_all();
                continue;
            }
            auto revised=[&]{return stopping || prior!=revision;};
            if(candidate || world.paused) {
                changed.wait(lock,revised);
                next=lastTick+interval;
                continue;
            }
            if(changed.wait_until(lock,next,revised)) {
                next=lastTick+interval;
                continue;
            }
            lastTick=Clock::now();
            world.advance(hybrid);
            if(hybrid) status=hybrid->status;
            ++generation;
            stepMs=std::chrono::duration<double,std::milli>(Clock::now()-lastTick).count();
            next+=interval;
            if(next+interval*5<lastTick) next=lastTick+interval;
        }
    }
public:
    explicit Simulation(Climate::Hybrid* device=nullptr):hybrid(device),
        status(device ? device->status : co2::Status::unavailable),worker([this]{run();}) {}
    ~Simulation() {
        { std::lock_guard<std::mutex> lock(guard); stopping=true; }
        changed.notify_all();
        worker.join();
    }
    void restore(const World& from) {
        std::lock_guard<std::mutex> lock(guard);
        candidate.reset();
        progress={};
        world=from;
        ++generation;
        reschedule();
    }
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
    bool acceptJump() {
        std::lock_guard<std::mutex> lock(guard);
        if(!candidate || !progress.ready()) return false;
        world=std::move(*candidate);
        candidate.reset();
        progress={};
        ++generation;
        reschedule();
        return true;
    }
    void cancelJump() {
        std::lock_guard<std::mutex> lock(guard);
        if(!candidate) return;
        candidate.reset();
        progress={};
        reschedule();
    }
    DriveResult submit(DriveCommand command) {
        std::lock_guard<std::mutex> lock(guard);
        if(candidate) return {world.ticks,false,false};
        const auto result=world.apply(command);
        if(result.accepted) ++generation;
        return result;
    }
    void togglePause() {
        std::lock_guard<std::mutex> lock(guard);
        if(candidate) return;
        world.paused=!world.paused;
        reschedule();
    }
    void speed(int value) {
        std::lock_guard<std::mutex> lock(guard);
        if(candidate || value<0 || value>=4 || world.speed==value) return;
        world.speed=value;
        reschedule();
    }
    void step(bool quarterSol) {
        std::unique_lock<std::mutex> lock(guard);
        changed.wait(lock,[&]{return !executing || candidate;});
        if(candidate) return;
        if(!quarterSol) world.paused=true;
        world.integrate(quarterSol ? uint64_t(round(solSeconds/24.)) : 1,false,hybrid);
        if(hybrid) status=hybrid->status;
        ++generation;
        reschedule();
    }
    void snapshot(World& out) const {
        std::lock_guard<std::mutex> lock(guard);
        out=world;
    }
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
    Sample sampleLocked() const {
        const double fraction=(world.paused || candidate) ? 0. :
            saturate(std::chrono::duration<double>(Clock::now()-lastTick).count()*10.);
        return {world.seconds(),stepMs,world.paused,world.speed,
                world.seconds()+6.*World::strides[world.speed]*fraction,status,world.co2Active,world.co2Accepted};
    }
public:
    Sample sample() const {
        std::lock_guard<std::mutex> lock(guard);
        return sampleLocked();
    }
    // One lock for the physical version, the display clock and diagnostics.
    // Reuse the reader-owned buffers when the world has not advanced.
    bool readFrame(Frame& out) const {
        std::lock_guard<std::mutex> lock(guard);
        out.time=sampleLocked();
        if(out.generation==generation) return false;
        out.data=world.climate;
        out.generation=generation;
        return true;
    }
};
} // namespace mars
