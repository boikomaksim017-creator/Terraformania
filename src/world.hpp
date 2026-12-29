#pragma once
#include "scale.hpp"
#include <array>
#include <chrono>
#include <condition_variable>
#include <mutex>
#include <thread>

namespace mars {
// The two basis vectors of the MOLA great circle projected into the equatorial
// plane. A solar phase can be evaluated once per tick for the whole transect.
struct SunPath {
    std::array<double,count> east{},north{};
    SunPath() {
        const double deg=tau/360.;
        const double a=17.328125*deg,b=-12.203125*deg,d=(294.796875-226.921875)*deg;
        const double dot=cos(a)*cos(b)*cos(d)+sin(a)*sin(b);
        const double norm=sqrt(1.-dot*dot);
        for(int i=0;i<count;++i) {
            double u=tau*i/count;
            east[i]=cos(a)*cos(u)+(cos(b)*cos(d)-cos(a)*dot)/norm*sin(u);
            north[i]=cos(b)*sin(d)/norm*sin(u);
        }
    }
};

// One surface heat reservoir per survey sample. This first dry-ground model
// assumes equinox, constant incoming flux and uniform thermal properties.
// One fixed 6 s integration step every 100 ms of active running time.
struct World {
    static constexpr double sol=88775.244;
    uint64_t ticks=0;
    bool paused=false;
    std::array<double,count> kelvin;
    World() { kelvin.fill(210.); }
    double seconds() const { return double(ticks)*6.; }
    int index(double x) const { return int(wrap(x)/step+.5)%count; }
    void advance() {
        if(paused) return;
        static const SunPath path;
        const double phase=-tau*fmod(seconds(),sol)/sol;
        const double a=cos(phase), b=sin(phase);
        constexpr double albedo=.25, emissivity=.95, capacity=90000.; // J/(m² K)
        for(int i=0;i<count;++i) {
            double& t=kelvin[i];
            const double light=fmax(0.,a*path.east[i]+b*path.north[i]);
            const double t2=t*t;
            const double net=(1.-albedo)*590.*light-emissivity*5.670374419e-8*t2*t2;
            t+=net*(6./capacity);
        }
        ++ticks;
    }
};

// The UI never reads a partially advanced field. No graphics, file I/O or
// Windows messages are required for the simulation to make progress.
class Simulation {
    using Clock=std::chrono::steady_clock;
    static constexpr auto interval=std::chrono::milliseconds(100);
    mutable std::mutex guard;
    std::condition_variable changed;
    World world;
    bool stopping=false;
    uint64_t revision=0;
    double stepMs=0;
    std::thread worker;

    void run() {
        std::unique_lock<std::mutex> lock(guard);
        auto next=Clock::now()+interval;
        while(!stopping) {
            const auto prior=revision;
            if(changed.wait_until(lock,next,[&]{return stopping || prior!=revision;})) {
                next=Clock::now()+interval;
                continue;
            }
            const auto begin=Clock::now();
            if(!world.paused) world.advance();
            stepMs=std::chrono::duration<double,std::milli>(Clock::now()-begin).count();
            next+=interval;
            // Do not simulate a backlog of suspended laptop time.
            if(next+interval*5<begin) next=begin+interval;
        }
    }
public:
    Simulation():worker([this]{run();}) {}
    ~Simulation() {
        { std::lock_guard<std::mutex> lock(guard); stopping=true; }
        changed.notify_one();
        worker.join();
    }
    void restore(const World& from) {
        std::lock_guard<std::mutex> lock(guard);
        world=from;
        ++revision;
        changed.notify_one();
    }
    void togglePause() {
        std::lock_guard<std::mutex> lock(guard);
        world.paused=!world.paused;
        ++revision;
        changed.notify_one();
    }
    void snapshot(World& out) const {
        std::lock_guard<std::mutex> lock(guard);
        out=world;
    }
    struct Sample { double seconds,kelvin,ms; bool paused; };
    Sample sample(double x) const {
        std::lock_guard<std::mutex> lock(guard);
        return {world.seconds(),world.kelvin[world.index(x)],stepMs,world.paused};
    }
};
} // namespace mars
