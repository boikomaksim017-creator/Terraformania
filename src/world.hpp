#pragma once
#include "scale.hpp"
#include "climate.hpp"
#include <array>
#include <chrono>
#include <condition_variable>
#include <mutex>
#include <thread>

namespace mars {
struct World {
    static constexpr double sol=solSeconds;
    static constexpr int strides[]={1,10,60,600};
    uint64_t ticks=0;
    bool paused=false;
    int speed=0;
    double meridian=-1.;
    Climate climate;
    // Last completed step, local to this snapshot. Neither these counters
    // nor the compute device are part of the save format.
    unsigned co2Active=0,co2Accepted=0;
    double seconds() const { return double(ticks)*6.; }
    int index(double x) const { return int(wrap(x)/step+.5)%count; }
    double temperature(double x) const { return climate.at(Track(meridian).at(x)).ground; }
    uint64_t integratePart(uint64_t steps,bool seasonal,Climate::Hybrid* hybrid=nullptr) {
        // Use mean daily light away from cave columns during long
        // jumps. Resolve the final sols everywhere, retaining all stocks.
        constexpr uint64_t fullDay=uint64_t(solSeconds/6.);
        const bool average=seasonal && steps>3*fullDay;
        // Resolve latent and sensible heat exchange several times per sol
        // even when using the daily mean flux in a long calendar jump.
        const uint64_t n=average ? fullDay/3 : (steps<600 ? steps : 600);
        climate.advance(seconds()+double(n)*3.,double(n)*6.,average,hybrid);
        co2Active=hybrid ? hybrid->active : 0u;
        co2Accepted=hybrid ? hybrid->accepted : 0u;
        const auto priorSol=uint64_t(seconds()/solSeconds);
        ticks+=n;
        if(uint64_t(seconds()/solSeconds)!=priorSol)
            climate.sheet.advance(climate.cells,solSeconds);
        if(seconds()-climate.archive.recent.last()[stats::Time]>=solSeconds/96.)
            climate.log(seconds());
        return n;
    }
    void integrate(uint64_t steps,bool seasonal=false,Climate::Hybrid* hybrid=nullptr) {
        while(steps) steps-=integratePart(steps,seasonal,hybrid);
    }
    void advance(Climate::Hybrid* hybrid=nullptr) {
        if(!paused) integrate(strides[speed],false,hybrid);
    }
    void changeTrack(double lon) { meridian=lon; }
    uint64_t nextSeasonTick() const {
        const auto ls=Sun(seconds()).ls;
        const double goal=seasonTime(double((int(ls/(tau*.25))+1)%4)*tau*.25);
        double dt=goal-fmod(seconds(),year);
        if(dt<.001) dt+=year;
        return ticks+uint64_t(ceil(dt/6.));
    }
    void nextSeason(Climate::Hybrid* hybrid=nullptr) {
        integrate(nextSeasonTick()-ticks,true,hybrid);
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
    uint64_t revision=0, generation=1;
    double stepMs=0;
    Clock::time_point lastTick=Clock::now();
    // Owned by the caller for the worker lifetime. All access, including
    // calendar jumps on a private copy, is serialised by guard.
    Climate::Hybrid* hybrid;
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
            if(!world.paused) { world.advance(hybrid); ++generation; }
            lastTick=begin;
            stepMs=std::chrono::duration<double,std::milli>(Clock::now()-begin).count();
            next+=interval;
            // Do not simulate a backlog of suspended laptop time.
            if(next+interval*5<begin) next=begin+interval;
        }
    }
public:
    explicit Simulation(Climate::Hybrid* compute=nullptr):hybrid(compute),worker([this]{run();}) {}
    ~Simulation() {
        { std::lock_guard<std::mutex> lock(guard); stopping=true; }
        changed.notify_one();
        worker.join();
    }
    void jumpPart(World& next,uint64_t remaining) {
        std::lock_guard<std::mutex> lock(guard);
        next.integratePart(remaining,true,hybrid);
    }
    void restore(const World& from) {
        std::lock_guard<std::mutex> lock(guard);
        world=from;
        ++generation;
        lastTick=Clock::now();
        ++revision;
        changed.notify_one();
    }
    bool toggleDrive(Vec point,int edge) {
        std::lock_guard<std::mutex> lock(guard);
        const int i=cellIndex(point.longitude(),point.latitude());
        auto& c=world.climate.cells[i];
        // Close only the accumulated interval before changing the load.
        if(c.pending>0.) {
            Climate::exchange(c,c.sunlight/c.pending,c.pending,grid()[i].inertia,&world.climate,i,
                              world.seconds()-.5*c.pending,world.climate.gradient(i));
            c.observe(c.nearAir,false);
            c.pending=c.sunlight=0.;
        }
        c.strata.drive^=1u<<edge;
        ++generation;
        return (c.strata.drive&(1u<<edge))!=0;
    }
    void togglePause() {
        std::lock_guard<std::mutex> lock(guard);
        world.paused=!world.paused;
        lastTick=Clock::now();
        ++revision;
        changed.notify_one();
    }
    // Stop exactly on a six-second tick. Use the same calendar integration
    // and reservoirs as Y, even for an eclipse several seasons away.
    void event(int moon) {
        std::lock_guard<std::mutex> lock(guard);
        const auto target=moon<0 ? Impact::when(Impact::countAt(world.ticks)) :
                                  nextTransit(world.ticks,moon);
        world.integrate(target-world.ticks,true,hybrid);
        world.paused=true;
        ++generation; ++revision;
        lastTick=Clock::now();
        changed.notify_one();
    }
    void configure(double meridian,int speed,char jump=0) {
        std::lock_guard<std::mutex> lock(guard);
        world.changeTrack(meridian);
        world.speed=speed;
        if(jump=='Y' || jump=='T' || jump=='.') ++generation;
        if(jump=='Y') world.nextSeason(hybrid);
        if(jump=='.') { world.paused=true; world.integrate(1,false,hybrid); }
        if(jump=='T') world.integrate(uint64_t(round(solSeconds/24.)),false,hybrid);
        lastTick=Clock::now();
        ++revision;
        changed.notify_one();
    }
    void snapshot(World& out) const {
        std::lock_guard<std::mutex> lock(guard);
        out=world;
    }
    bool readClimate(uint64_t& seen,Climate& out,double* time=nullptr) const {
        std::lock_guard<std::mutex> lock(guard);
        if(time) *time=world.seconds();
        if(seen==generation) return false;
        out=world.climate;
        seen=generation;
        return true;
    }
    struct Sample {
        double seconds,kelvin,ms;
        bool paused;
        int speed;
        double display;
        co2::Status status;
        unsigned active,accepted;
    };
    Sample sample(double x) const {
        std::lock_guard<std::mutex> lock(guard);
        double fraction=world.paused ? 0. : saturate(std::chrono::duration<double>(Clock::now()-lastTick).count()*10.);
        return {world.seconds(),world.temperature(x),stepMs,world.paused,world.speed,
                world.seconds()+6.*World::strides[world.speed]*fraction,
                hybrid ? hybrid->status : co2::Status::unavailable,
                world.co2Active,world.co2Accepted};
    }
};
} // namespace mars
