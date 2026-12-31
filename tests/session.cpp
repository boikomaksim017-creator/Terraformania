#include "../src/platform/resources.hpp"
#include "../src/runtime/session.hpp"
#include "../src/storage/save.hpp"
#include <cassert>
#include <cstdio>
#include <future>

using namespace mars;
static void waitFor(Simulation& sim,uint64_t tick) {
    for(int i=0;i<3000 && sim.poll().completed<tick;++i)
        std::this_thread::sleep_for(std::chrono::milliseconds(10));
    assert(sim.poll().completed>=tick);
}
// Hold the ordinary solver after it has started changing columns. The
// renderer and save code must both finish before the backend can return.
struct BlockedStep final:co2::Backend {
    std::promise<void> sent,release;
    co2::Status dispatch(const co2::Input*,co2::Result*,unsigned count,co2::Times&) noexcept override {
        assert(count>0);
        sent.set_value();
        release.get_future().wait();
        return co2::Status::device;
    }
};

static void checkPublication() {
    World initial,copy;
    initial.speed=3;
    initial.paused=true;
    initial.integrate(7);
    BlockedStep device;
    Climate::Hybrid backend(device);
    Simulation sim(&backend);
    sim.restore(initial);
    Simulation::Frame first,held;
    assert(sim.readFrame(first));
    sim.togglePause();
    assert(device.sent.get_future().wait_for(std::chrono::seconds(30))==std::future_status::ready);
    auto reader=std::async(std::launch::async,[&]{
        const auto info=sim.sample();
        assert(!info.paused && info.seconds==initial.seconds());
        assert(sim.readFrame(held) && held.version()==first.version());
        assert(held.info().seconds==info.seconds && !sim.readFrame(held));
        assert(&first.climate()==&held.climate());
        sim.snapshot(copy);
        assert(copy.ticks==initial.ticks && !copy.paused);
        for(int i=0;i<cellCount;++i) {
            const auto& c=initial.climate.cells[i];
            assert(copy.climate.cells[i].ground==c.ground && held.climate().cells[i].gas==c.gas);
        }
    });
    const auto ready=reader.wait_for(std::chrono::seconds(10));
    device.release.set_value();
    assert(ready==std::future_status::ready);
    reader.get();
    sim.togglePause();
    sim.snapshot(copy);
    assert(copy.paused && copy.ticks>=initial.ticks+600 && (copy.ticks-initial.ticks)%600==0);
    assert(sim.readFrame(first) && first.info().seconds==copy.seconds());
    assert(first.info().status==co2::Status::device && first.version()>held.version());
    const auto drive=sim.submit({0,0});
    assert(drive.accepted && drive.tick==copy.ticks && drive.enabled);
    assert(first.climate().cells[0].strata.drive==0);
    sim.step(false);
    sim.restore(initial);
    assert(held.info().seconds==initial.seconds());
    assert(held.climate().cells[0].ground==initial.climate.cells[0].ground);
    initial.integrate(copy.ticks-initial.ticks);
    for(int i=0;i<cellCount;++i)
        assert(first.climate().cells[i].gas==initial.climate.cells[i].gas &&
               first.climate().cells[i].ground==initial.climate.cells[i].ground);
    std::puts("Frames and saves during a blocked ordinary step, retained versions and CPU retry passed.");
}

int main() {
    constexpr uint64_t cutoff=3*uint64_t(solSeconds/6.);
    static_assert(!StepPlan::choose(cutoff,true).grouped);
    static_assert(StepPlan::choose(cutoff+1,true).grouped);
    static_assert(!StepPlan::choose(cutoff+1,false).grouped);
    assert(loadPlanet());
    checkPublication();
    World initial,copy;
    initial.paused=true;
    initial.integrate(7);
    Simulation sim;
    sim.restore(initial);
    Simulation::Frame frame;
    assert(sim.readFrame(frame) && frame.info().seconds==42.);
    const auto version=frame.version();
    selectSection(1.2);
    assert(!sim.readFrame(frame) && frame.version()==version);
    assert(!sim.submit({-1,0}).accepted && !sim.submit({1,soil::beds-1}).accepted);
    assert(!sim.readFrame(frame));
    const auto plan=sim.request(CalendarPlan{59183,true});
    assert(!sim.submit({0,1}).accepted);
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
    const auto report=sim.poll().timing;
    assert(report.ticks==600 && report.steps==1 && report.transfers==1);
    assert(report.total()>0. && report.wind>=0. && report.columns>=0.);
    assert(sim.acceptJump() && !sim.acceptJump());
    assert(sim.sample().timing.total()==report.total());
    sim.snapshot(copy);
    initial.integrate(600);
    assert(copy.ticks==607 && copy.paused);
    for(int i=0;i<cellCount;++i)
        assert(copy.climate.cells[i].gas==initial.climate.cells[i].gas &&
               copy.climate.cells[i].ground==initial.climate.cells[i].ground);
    assert(sim.readFrame(frame) && frame.info().seconds==607.*6.);
    assert(frame.climate().cells[0].gas==initial.climate.cells[0].gas);
    sim.togglePause();
    for(int i=0;i<20;++i) {
        selectSection(.1*i);
        sim.speed(0);
        std::this_thread::sleep_for(std::chrono::milliseconds(25));
    }
    sim.togglePause();
    sim.snapshot(copy);
    assert(copy.ticks>607);
    World replay;
    replay.paused=true;
    replay.integrate(7);
    sim.restore(replay);
    assert(!sim.sample().timing.steps && sim.sample().ms==0.);
    int id=0;
    while(id<cellCount && (replay.climate.cells[id].pending<=0. ||
          replay.climate.cells[id].sunlight<=0.)) ++id;
    assert(id<cellCount);
    const auto cmd=DriveCommand::at(grid()[id].normal,2);
    assert(cmd.cell==id);
    for(int j=0;j<2;++j) {
        const auto result=sim.submit(cmd);
        assert(result.tick==replay.ticks && result.accepted && result.enabled==(j==0));
        assert(replay.apply(cmd).enabled==result.enabled);
        assert(replay.climate.cells[id].pending==0.);
        for(int k=0;k<8;++k) { sim.step(false); replay.integrate(1); }
    }
    sim.snapshot(copy);
    const auto& a=copy.climate.cells[id];
    const auto& b=replay.climate.cells[id];
    assert(copy.ticks==replay.ticks && a.strata.drive==0 && a.strata.work>0.);
    assert(a.strata.work==b.strata.work && a.gas==b.gas && a.ground==b.ground);
    for(int k=0;k<soil::beds;++k) assert(a.strata.bed[k].kg==b.strata.bed[k].kg);
    assert(copy.climate.budget().water()==replay.climate.budget().water());
    std::puts("Drive command replay and consistent frame passed.");
    std::puts("Calendar publication, cancellation, view-independent clock passed.");
}
