#include "../src/platform/resources.hpp"
#include "co2.hpp"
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
    std::puts("Blocked dispatch, cancellation, command and second jump: full saved states equal");
}

// Loss here happens before the first physical exchange. The column
// dispatch must not run, and the same step must commit on CPU exactly once.
static void interruptOptics() {
    struct Lost final : co2::Backend {
        unsigned calls=0;
        bool supportsOptics() const noexcept override { return true; }
        co2::Status optics(const ir::OpticalInput*,ir::Slabs*,unsigned n,co2::Times&) noexcept override {
            assert(n==cellCount);
            ++calls;
            return co2::Status::device;
        }
        co2::Status dispatch(const co2::Input*,co2::Result*,unsigned,co2::Times&) noexcept override {
            assert(false);
            return co2::Status::device;
        }
    } lost;
    Climate::Hybrid batch(lost);
    World a,b;
    for(int k=0;k<2;++k) {
        a.integrate(600);
        b.integrate(600,false,&batch);
        assert(image(a)==image(b));
        assert(!batch.work && !batch.optics && !batch.opticalCount && lost.calls==1);
    }
    std::puts("Lost device during optical transfer: CPU continuation matches exactly.");
}
static void rejectOptics() {
    struct Broken final : co2::Backend {
        unsigned calls=0;
        co2::Status failure=co2::Status::memory;
        ir::Slabs first{};
        bool supportsOptics() const noexcept override { return true; }
        co2::Status optics(const ir::OpticalInput*,ir::Slabs* out,unsigned n,co2::Times&) noexcept override {
            ++calls;
            if(failure!=co2::Status::invalid) return failure;
            std::fill_n(out,n,first);
            // The reference column is exact. A bad value elsewhere must
            // also discard the batch, without exposing a partial result.
            out[n-1][7][11]=NAN;
            return co2::Status::ready;
        }
        co2::Status dispatch(const co2::Input*,co2::Result*,unsigned,co2::Times&) noexcept override {
            assert(false);
            return co2::Status::device;
        }
    } bad;
    World world;
    const auto& cells=world.climate.cells;
    bad.first=ir::absorption(cells.front(),Mixture(cells.front().gas));
    for(auto error:{co2::Status::memory,co2::Status::shader,co2::Status::invalid}) {
        bad.failure=error;
        bad.calls=0;
        Climate::Hybrid batch(bad);
        batch.prepareOptics(cells,10);
        assert(!batch.opticalDepth(0) && bad.calls==0);
        batch.prepareOptics(cells,20);
        assert(batch.opticalStatus==error && batch.work && !batch.optics);
        batch.prepareOptics(cells,600);
        assert(!batch.opticalDepth(0) && bad.calls==1);
    }
    std::puts("IR: failed optional stage stays disabled after allocation, shader or output error.");
}

int main() {
    assert(mars::loadPlanet());
    mars::testco2::check();
    interruptDispatch();
    interruptOptics();
    rejectOptics();
}
