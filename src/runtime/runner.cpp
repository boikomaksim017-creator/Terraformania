#include "session.hpp"

namespace mars {
JumpProgress Simulation::begin(CalendarPlan plan) {
    if(candidate || plan.goal<=world.ticks) return {};
    candidate=std::make_shared<World>(world);
    if(plan.pauseAtEnd) candidate->paused=true;
    progress={world.ticks,plan.goal,world.ticks};
    reschedule();
    return progress;
}

void Simulation::run() {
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

void Simulation::restore(const World& from) {
    std::lock_guard<std::mutex> lock(guard);
    candidate.reset();
    progress={};
    world=from;
    ++generation;
    reschedule();
}

bool Simulation::acceptJump() {
    std::lock_guard<std::mutex> lock(guard);
    if(!candidate || !progress.ready()) return false;
    world=std::move(*candidate);
    candidate.reset();
    progress={};
    ++generation;
    reschedule();
    return true;
}

void Simulation::cancelJump() {
    std::lock_guard<std::mutex> lock(guard);
    if(!candidate) return;
    candidate.reset();
    progress={};
    reschedule();
}

DriveResult Simulation::submit(DriveCommand command) {
    std::lock_guard<std::mutex> lock(guard);
    if(candidate) return {world.ticks,false,false};
    const auto result=world.apply(command);
    if(result.accepted) ++generation;
    return result;
}

void Simulation::togglePause() {
    std::lock_guard<std::mutex> lock(guard);
    if(candidate) return;
    world.paused=!world.paused;
    reschedule();
}

void Simulation::speed(int value) {
    std::lock_guard<std::mutex> lock(guard);
    if(candidate || value<0 || value>=4 || world.speed==value) return;
    world.speed=value;
    reschedule();
}

void Simulation::step(bool quarterSol) {
    std::unique_lock<std::mutex> lock(guard);
    changed.wait(lock,[&]{return !executing || candidate;});
    if(candidate) return;
    if(!quarterSol) world.paused=true;
    world.integrate(quarterSol ? uint64_t(round(solSeconds/24.)) : 1,false,hybrid);
    if(hybrid) status=hybrid->status;
    ++generation;
    reschedule();
}

void Simulation::snapshot(World& out) const {
    std::lock_guard<std::mutex> lock(guard);
    out=world;
}

Simulation::Sample Simulation::sampleLocked() const {
    const double fraction=(world.paused || candidate) ? 0. :
        saturate(std::chrono::duration<double>(Clock::now()-lastTick).count()*10.);
    return {world.seconds(),stepMs,world.paused,world.speed,
            world.seconds()+6.*World::strides[world.speed]*fraction,status,world.co2Active,world.co2Accepted};
}

bool Simulation::readFrame(Frame& out) const {
    std::lock_guard<std::mutex> lock(guard);
    out.time=sampleLocked();
    if(out.generation==generation) return false;
    out.data=world.climate;
    out.generation=generation;
    return true;
}

} // namespace mars
