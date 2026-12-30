#include "../src/platform/resources.hpp"
#include "../src/render/ground.hpp"
#include "../src/view/instruments.hpp"
#include "../src/render/globe.hpp"
#include "../src/runtime/session.hpp"
#include <algorithm>
#include <chrono>
#include <cstdio>
#include <fstream>
#include <sstream>
#include <cassert>

#ifdef _WIN32
#include "../src/tools/co2_benchmark.hpp"
#endif
using namespace mars;
using Clock=std::chrono::steady_clock;
static unsigned sample=0;
template<class Work>
bool measure(std::ofstream& report,const char* scene,double limit,Work work,int repetitions=1) {
    std::vector<double> timings;
    for(int i=-5;i<40;++i) {
        const auto startTime=Clock::now();
        for(int j=0;j<repetitions;++j) sample+=work(i+5);
        const auto ms=std::chrono::duration<double,std::milli>(Clock::now()-startTime).count();
        if(i>=0) timings.push_back(ms/repetitions);
    }
    std::sort(timings.begin(),timings.end());
    double median=.5*(timings[19]+timings[20]),p95=timings[37];
    std::printf("%s median %.6f ms p95 %.6f ms (median limit %.1f ms)\n",scene,median,p95,limit);
    report<<"| "<<scene<<" | "<<median<<" | "<<p95<<" | "<<limit<<" |\n";
    return median>0 && median<=limit;
}
int main() {
    std::ofstream report("build/performance.md");
    if(!report) return 1;
    report<<"### Mars v0.20.0 · CPU 1920 × 1080 · 40 frames after warm-up\n\n"
          <<"| Scene | Median (ms) | p95 (ms) | Median limit (ms) |\n|---|---:|---:|---:|\n";
    if(!loadPlanet()) return 1;
    World world;
    fields.update(world.climate,Chart::natural);
    Surface s;
    if(!s.resize(1920,1080)) return 1;
    Camera camera;
    StoneCache cache;
    struct Scene { const char* name; double span,limit; };
    const Scene scenes[]={{"Orbit",camera.maxSpan(s.w,s.h),65},{"Terrain",18000,40},
                          {"Stones",10,50},{"Close-up",1,80}};
    bool ok=true;
    for(auto scene:scenes) {
        camera.span=scene.span;
        Sun sun(12000.);
        ok &= measure(report,scene.name,scene.limit,[&](int i){
            camera.pan(1.75,0,s.h);
            drawLandscape(s,camera,&cache,1.1,&sun);
            drawScale(s,camera,ScaleMode::grid);
            return s.pixels[i*3813];
        });
    }
    Orbit system;
    system.zoom=Orbit::overview;
    system.latitude=48.*deg;
    ok &= measure(report,"Mars system",65.,[&](int i){
        drawGlobe(s,system,60.*i);
        return s.pixels[i*3813];
    });
    system.target=1;
    system.zoom=1.;
    ok &= measure(report,"Phobos",100.,[&](int i){
        system.longitude=i*.04;
        drawGlobe(s,system,60.*i);
        return s.pixels[i*3813];
    });
    const auto& cave=caverns()[0];
    selectSection(cave.site.longitude());
    fields.updateTrack();
    camera.x=wrap(cave.site.latitude()*radius);
    camera.span=cave.span(); camera.shift=-.30;
    const Sun noon;
    ok &= measure(report,"Cave section",55.,[&](int i){
        camera.pan(1.75,0,s.h);
        drawLandscape(s,camera,&cache,1.1,&noon);
        drawScale(s,camera,ScaleMode::grid);
        return s.pixels[i*3813];
    });
    fields.update(world.climate,Chart::temperature);
    probe::Instruments device;
    device.ui.x=960; device.ui.y=540;
    device.ui.adaptive=true;
    ok &= measure(report,"Cave temperature and probe",140.,[&](int i){
        camera.pan(1.75,0,s.h);
        device.prepare(s.w,s.h,world.climate,Orbit{},camera,0.,0.);
        drawLandscape(s,camera,&cache,1.1,&noon);
        device.canvas.paint(s,device.canvas.layer);
        drawScale(s,camera,ScaleMode::grid);
        device.canvas.paint(s,device.canvas.hud);
        return s.pixels[i*3813];
    });
    fields.update(world.climate,Chart::natural);
    selectSection(357.82*deg);
    fields.updateTrack();
    camera.x=81.01*deg*radius;
    camera.span=2650.; camera.shift=-.295;
    const Sun summer( seasonTime(90.*deg) );
    ok &= measure(report,"SHARAD section",115.,[&](int i){
        camera.pan(1.75,0,s.h);
        drawLandscape(s,camera,&cache,1.1,&summer);
        drawScale(s,camera,ScaleMode::grid);
        return s.pixels[i*3813];
    });
    ok &= measure(report,"Glaciers (one sol)",25.,[&](int i){
        world.climate.sheet.advance(world.climate.cells,solSeconds);
        return unsigned(world.climate.sheet.h[iceW+i]);
    });
    ok &= measure(report,"Global climate (7,200 cells)",5.,[&](int i){
        world.advance();
        return unsigned(world.climate.cells[i].ground*1000.);
    });
    // At the fastest continuous speed every air volume advances in
    // every frame of this test, including horizontal redistribution.
    world.speed=3;
    ok &= measure(report,"Atmosphere (57,600 layers, 1 h)",100.,[&](int i){
        world.advance();
        return unsigned(world.climate.cells[i].layers[3].temperature*1000.);
    });
    {
        Simulation sim;
        world.paused=true;
        sim.restore(world);
        Simulation::Frame frame;
        sim.readFrame(frame);
        // A single cached read can be shorter than one Windows clock tick.
        // Measure 4096 calls per sample and keep the original per-call limit.
        ok &= measure(report,"Read unchanged frame",1.,[&](int){
            const bool copied=sim.readFrame(frame);
            assert(!copied);
            return unsigned(frame.version());
        },4096);
        // Measure the copy alone. Trigger a generation change outside timing.
        std::vector<double> timings;
        for(int i=-5;i<40;++i) {
            sim.step(false);
            const auto begin=Clock::now();
            const bool copied=sim.readFrame(frame);
            const auto dt=std::chrono::duration<double,std::milli>(Clock::now()-begin).count();
            assert(copied);
            if(i>=0) timings.push_back(dt);
        }
        std::sort(timings.begin(),timings.end());
        const auto& c=frame.climate();
        const auto buffer=c.cells.size()*sizeof(Column)+c.caves.size()*sizeof(CaveState)+
                          c.sheet.h.size()*sizeof(double);
        const double median=.5*(timings[19]+timings[20]);
        std::printf("Frame arrays %llu bytes, copy median %.3f ms, p95 %.3f ms\n",
                    (unsigned long long)buffer,median,timings[37]);
        report<<"| Frame copy ("<<buffer<<" bytes) | "<<median<<" | "<<timings[37]<<" | measured |\n";
    }
    std::printf("Cache: %llu hits / %llu misses. Sample %u\n",
                (unsigned long long)cache.hits,(unsigned long long)cache.misses,sample);
    report<<"\nCPU reference renderer, active grid, moving camera. No presentation or GPU timing.\n";
#ifdef _WIN32
    // Exercise the real compiled shader even on runners without an adapter.
    std::ostringstream columns;
    ok &= co2::benchmark(columns,true);
    report<<columns.str();
    std::printf("%s",columns.str().c_str());
#endif
    report.close();
    if(!ok || !report || !cache.hits || !sample) return 1;
    return 0;
}
