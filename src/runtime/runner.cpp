#include "session.hpp"

namespace mars {
// A command takes effect at a completed tick. Readers never take this
// wait and can keep rendering the previous version during the solve.
std::unique_lock<std::mutex> Simulation::commandLock(bool usesBackend) {
    std::unique_lock<std::mutex> lock(guard);
    ++waitingCommands;
    changed.wait(lock,[&]{return !advancing && (!usesBackend || !executing || candidate);});
    if(!--waitingCommands) changed.notify_all();
    return lock;
}

void Simulation::prepareSpare(const World& from) {
    if(spare.use_count()==1) *spare=from;
    else spare=std::make_shared<World>(from);
}

JumpProgress Simulation::begin(CalendarPlan plan) {
    if(candidate || plan.goal<=world->ticks) return {};
    prepareSpare(*world);
    candidate=std::move(spare);
    if(plan.pauseAtEnd) candidate->paused=true;
    progress={world->ticks,plan.goal,world->ticks};
    reschedule();
    return progress;
}

void Simulation::advance(std::unique_lock<std::mutex>& lock,uint64_t manualTicks) {
    const auto start=Clock::now();
    advancing=true;
    lock.unlock();
    try {
        prepareSpare(*world);
        if(manualTicks) {
            if(manualTicks==1) spare->paused=true;
            spare->integrate(manualTicks,false,hybrid);
        } else spare->advance(hybrid);
    } catch(...) {
        lock.lock();
        advancing=false;
        changed.notify_all();
        throw;
    }
    lock.lock();
    world.swap(spare);
    if(hybrid) status=hybrid->status;
    ++generation;
    lastTick=Clock::now();
    stepMs=std::chrono::duration<double,std::milli>(lastTick-start).count();
    advancing=false;
    changed.notify_all();
}

void Simulation::run() {
    std::unique_lock<std::mutex> lock(guard);
    auto next=Clock::now()+interval;
    while(!stopping) {
        const auto prior=revision;
        // Even when every deadline is missed, a queued pause or command
        // owns the next tick boundary before the solver starts catching up.
        if(waitingCommands) {
            changed.wait(lock,[&]{return stopping || !waitingCommands;});
            if(prior!=revision) next=lastTick+interval;
            continue;
        }
        if(candidate && !progress.ready()) {
            auto pending=candidate;
            const auto left=progress.goal-progress.completed;
            executing=true;
            lock.unlock();
            pending->integratePart(left,true,hybrid);
            lock.lock();
            executing=false;
            if(hybrid) status=hybrid->status;
            if(pending==candidate) {
                progress.completed=pending->ticks;
                progress.timing.add(pending->timing);
            }
            else next=lastTick+interval;
            changed.notify_all();
            continue;
        }
        auto revised=[&]{return stopping || prior!=revision;};
        if(advancing || candidate || world->paused) {
            changed.wait(lock,revised);
            next=lastTick+interval;
            continue;
        }
        if(changed.wait_until(lock,next,revised) || advancing) {
            next=lastTick+interval;
            continue;
        }
        const auto started=Clock::now();
        advance(lock);
        next+=interval;
        if(next+interval*5<started) next=started+interval;
    }
}

void Simulation::restore(const World& from) {
    auto lock=commandLock();
    prepareSpare(from);
    spare->timing={};
    stepMs=0.;
    candidate.reset();
    progress={};
    world.swap(spare);
    ++generation;
    reschedule();
}

bool Simulation::acceptJump() {
    std::lock_guard<std::mutex> lock(guard);
    if(!candidate || !progress.ready()) return false;
    spare=std::move(world);
    world=std::move(candidate);
    world->timing=progress.timing;
    stepMs=world->timing.total();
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
    auto lock=commandLock();
    if(candidate) return {world->ticks,false,false};
    // A held frame must retain even pending energy and drive state.
    const bool held=world.use_count()>1;
    if(held) prepareSpare(*world);
    const auto result=(held ? spare : world)->apply(command);
    if(result.accepted) {
        if(held) world.swap(spare);
        ++generation;
    }
    return result;
}

void Simulation::togglePause() {
    auto lock=commandLock();
    if(candidate) return;
    world->paused=!world->paused;
    reschedule();
}

void Simulation::speed(int value) {
    auto lock=commandLock();
    if(candidate || value<0 || value>=4 || world->speed==value) return;
    world->speed=value;
    reschedule();
}

void Simulation::step(bool quarterSol) {
    auto lock=commandLock(true);
    if(candidate) return;
    advance(lock,quarterSol ? uint64_t(round(solSeconds/24.)) : 1);
    reschedule();
}

void Simulation::snapshot(World& out) const {
    std::lock_guard<std::mutex> lock(guard);
    out=*world;
}

Simulation::Sample Simulation::sampleLocked() const {
    const double fraction=(world->paused || candidate) ? 0. :
        saturate(std::chrono::duration<double>(Clock::now()-lastTick).count()*10.);
    return {world->seconds(),stepMs,world->paused,world->speed,
            world->seconds()+6.*World::strides[world->speed]*fraction,status,world->co2Active,world->co2Accepted,world->timing};
}

bool Simulation::readFrame(Frame& out) const {
    std::lock_guard<std::mutex> lock(guard);
    out.time=sampleLocked();
    if(out.generation==generation && out.data==world) return false;
    out.data=world;
    out.generation=generation;
    return true;
}

} // namespace mars
