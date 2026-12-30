#include "../src/platform/resources.hpp"
#include "cuda.hpp"
#include <cassert>
#include <atomic>
#include <future>
#include <cstdio>

using namespace mars;
// A simulated failure after upload. The UI can cancel a pending dispatch
// and queue a different destination without touching the old workspace.
struct HeldDevice final:co2::Backend {
    std::promise<void> sent,release;
    std::atomic<int> calls{0};
    co2::Status dispatch(const co2::Input*,co2::Result*,unsigned count,co2::Times&) noexcept override {
        assert(count>0);
        ++calls;
        sent.set_value();
        release.get_future().wait();
        return co2::Status::device;
    }
};
static std::vector<char> image(const World& world) {
    Save s; s.world=world;
    std::vector<char> bytes;
    assert(storage::encode(s,bytes));
    return bytes;
}
static void interruptDispatch() {
    HeldDevice device;
    Climate::Hybrid backend(device);
    World original,copy;
    original.paused=true; original.integrate(7);
    Simulation simulation(&backend);
    simulation.restore(original);
    auto before=image(original);
    simulation.request(CalendarPlan{607,true});
    assert(device.sent.get_future().wait_for(std::chrono::seconds(30))==std::future_status::ready);
    assert(!simulation.acceptJump());
    simulation.snapshot(copy);
    assert(before==image(copy));
    simulation.cancelJump();
    assert(!simulation.acceptJump());
    const auto command=DriveCommand{0,0};
    assert(simulation.submit(command).tick==original.ticks && original.apply(command).enabled);
    simulation.request(CalendarPlan{607,true});
    device.release.set_value();
    original.integrate(600);
    for(int k=0;k<2000 && !simulation.poll().ready();++k) std::this_thread::sleep_for(std::chrono::milliseconds(10));
    assert(simulation.acceptJump());
    simulation.snapshot(copy);
    assert(image(copy)==image(original) && device.calls==1 && !backend.work);
    std::puts("Blocked dispatch, cancellation, command and second jump: full format-15 state equal");
}

int main() {
    assert(mars::loadPlanet());
    mars::testco2::check();
    mars::testco2::checkCuda();
    interruptDispatch();
}
