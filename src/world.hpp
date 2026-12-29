#pragma once
#include "scale.hpp"
#include <array>
#include <chrono>
#include <condition_variable>
#include <mutex>
#include <thread>

namespace mars {
// Cache phase coefficients independently of the selected meridian.
struct Angles {
    std::array<double,count> c{},s{};
    Angles() {
        for(int i=0;i<count;++i) {
            c[i]=cos(tau*i/count);
            s[i]=sin(tau*i/count);
        }
    }
};
struct World {
    static constexpr double sol=solSeconds;
    static constexpr int strides[]={1,10,60,600};
    uint64_t ticks=0;
    bool paused=false;
    int speed=0;
    double meridian=-1.;
    std::array<double,count> kelvin;
    World() { kelvin.fill(210.); }
    double seconds() const { return double(ticks)*6.; }
    int index(double x) const { return int(wrap(x)/step+.5)%count; }
    void integrate(uint64_t steps) {
        static const Angles angles;
        const Track track(meridian);
        constexpr double albedo=.25, emissivity=.95, capacity=90000.;
        while(steps) {
            // Bound every thermal integration step to 360 simulated seconds.
            const uint64_t n=steps<60 ? steps : 60;
            const Sun sun(seconds()+double(n)*3.);
            const double a=sun.dir.dot(track.a), b=sun.dir.dot(track.b);
            for(int i=0;i<count;++i) {
                double& t=kelvin[i];
                const double light=fmax(0.,a*angles.c[i]+b*angles.s[i]);
                const double t2=t*t;
                const double net=(1.-albedo)*sun.flux*light-emissivity*5.670374419e-8*t2*t2;
                t+=net*(double(n)*6./capacity);
            }
            ticks+=n;
            steps-=n;
        }
    }
    void advance() {
        if(!paused) integrate(strides[speed]);
    }
    void equilibrate(uint64_t target) {
        // On a geographically new section or a season jump we have no
        // continuous history. Warm up on the preceding three sols.
        constexpr uint64_t history=uint64_t(3.*solSeconds/6.);
        ticks=target>history ? target-history : 0;
        kelvin.fill(210.);
        integrate(target-ticks);
    }
    void changeTrack(double lon) {
        if(meridian==lon) return;
        meridian=lon;
        equilibrate(ticks);
    }
    void nextSeason() {
        const auto ls=Sun(seconds()).ls;
        const double goal=seasonTime(double((int(ls/(tau*.25))+1)%4)*tau*.25);
        double dt=goal-fmod(seconds(),year);
        if(dt<.001) dt+=year;
        equilibrate(ticks+uint64_t(ceil(dt/6.)));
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
    Clock::time_point lastTick=Clock::now();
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
            lastTick=begin;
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
        lastTick=Clock::now();
        ++revision;
        changed.notify_one();
    }
    void togglePause() {
        std::lock_guard<std::mutex> lock(guard);
        world.paused=!world.paused;
        lastTick=Clock::now();
        ++revision;
        changed.notify_one();
    }
    void configure(double meridian,int speed,char jump=0) {
        std::lock_guard<std::mutex> lock(guard);
        world.changeTrack(meridian);
        world.speed=speed;
        if(jump=='Y') world.nextSeason();
        if(jump=='T') world.integrate(uint64_t(round(solSeconds/24.)));
        lastTick=Clock::now();
        ++revision;
        changed.notify_one();
    }
    void snapshot(World& out) const {
        std::lock_guard<std::mutex> lock(guard);
        out=world;
    }
    struct Sample { double seconds,kelvin,ms; bool paused; int speed; double display; };
    Sample sample(double x) const {
        std::lock_guard<std::mutex> lock(guard);
        double fraction=world.paused ? 0. : saturate(std::chrono::duration<double>(Clock::now()-lastTick).count()*10.);
        return {world.seconds(),world.kelvin[world.index(x)],stepMs,world.paused,world.speed,
                world.seconds()+6.*World::strides[world.speed]*fraction};
    }
};
} // namespace mars
