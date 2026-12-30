#include "../src/resources.hpp"
#include "../src/session.hpp"
#include "../src/save.hpp"
#include <cassert>
#include <cstdio>

using namespace mars;
static void waitFor(Simulation& sim,uint64_t tick) {
    for(int i=0;i<3000 && sim.poll().completed<tick;++i)
        std::this_thread::sleep_for(std::chrono::milliseconds(10));
    assert(sim.poll().completed>=tick);
}
int main() {
    constexpr uint64_t cutoff=3*uint64_t(solSeconds/6.);
    static_assert(!StepPlan::choose(cutoff,true).meanLight);
    static_assert(StepPlan::choose(cutoff+1,true).meanLight);
    static_assert(!StepPlan::choose(cutoff+1,false).meanLight);
    assert(loadPlanet());
    World initial,copy;
    initial.paused=true;
    initial.integrate(7);
    Simulation sim;
    sim.restore(initial);
    const auto plan=sim.request(CalendarPlan{59183,true});
    assert(plan.first==7 && plan.goal==59183);
    assert(!sim.request(CalendarPlan{8,true}).goal);
    waitFor(sim,8);
    sim.snapshot(copy);
    assert(copy.ticks==7 && copy.climate.cells[0].pending==initial.climate.cells[0].pending);
    sim.cancelJump();
    assert(!sim.acceptJump());
    sim.snapshot(copy);
    assert(copy.ticks==7 && copy.paused);
    sim.request(CalendarPlan{607,true});
    waitFor(sim,607);
    sim.snapshot(copy);
    assert(copy.ticks==7);
    assert(sim.acceptJump() && !sim.acceptJump());
    sim.snapshot(copy);
    initial.integrate(600);
    assert(copy.ticks==607 && copy.paused);
    for(int i=0;i<cellCount;++i)
        assert(copy.climate.cells[i].gas==initial.climate.cells[i].gas &&
               copy.climate.cells[i].ground==initial.climate.cells[i].ground);
    sim.togglePause();
    for(int i=0;i<20;++i) {
        selectSection(.1*i);
        sim.speed(0);
        std::this_thread::sleep_for(std::chrono::milliseconds(25));
    }
    sim.togglePause();
    sim.snapshot(copy);
    assert(copy.ticks>607);
    std::puts("Calendar publication, cancellation, view-independent clock passed.");
}
