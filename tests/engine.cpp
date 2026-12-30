#include "../src/platform/resources.hpp"
#include "instruments.hpp"
#include "../src/runtime/session.hpp"
#include "../src/storage/save.hpp"
#include "caves.hpp"
#include "memory.hpp"
#include "water.hpp"
#include "thermal.hpp"
#include "clouds.hpp"
#include "../src/render/ground.hpp"
#include <cassert>
#include <chrono>
#include <fstream>
#include <cstdio>
#include <limits>
#include <string>

using namespace mars;
namespace fs=std::filesystem;
int main() {
    // Match separate runs, pauses and continuation from a saved simulation.
    assert(loadPlanet());
    Save original;
    checkInstruments(original.world);
    checkCaveExchange(original.world);
    checkBodies(original.world);
    checkClouds();
    checkMemory(original.world);
    checkWater(original.world);
    auto& climate=original.world.climate;
    // Begin with a physical plate and a supply expiring during continuation.
    const auto& gallery=cave::plans()[0].room[0];
    assert(climate.caves[0].zone[0].install(gallery,400.,400.*1223.));
    climate.cells[111].liquid=.15;
    climate.cells[111].poolT=274.;
    climate.cells[111].strata.bed[0].liquid=.002;
    climate.caves[0].zone[1].skin[cave::Wall].liquid=.003;
    climate.log(0.,true);
    const auto initial=original.world.climate.caves[0].zone[1].skin[cave::Wall].t;
    original.world.climate.cells[cellIndex(originLon,0.)].strata.drive=5;
    const auto t0=original.temperature(0),t1=original.temperature(length*.5);
    original.camera.span=1.5;
    original.camera.shift=.21;
    original.camera.x=length-.1;
    original.mode=ScaleMode::grid;
    for(int i=0;i<200;++i) original.world.advance();
    assert(original.temperature(0)>t0 && original.temperature(length*.5)<t1);
    assert(original.index(original.camera.x)==0);
    const auto path=fs::temp_directory_path()/("mars-test-"+
        std::to_string(std::chrono::steady_clock::now().time_since_epoch().count())+".mars");
    // A restart in the middle of a phase change must retain actual
    // liquid inventories, even when the resumed world loses them soon.
    {
        Save wet=original,copy;
        auto& cell=wet.world.climate.cells[2];
        cell.liquid=.7; cell.poolT=273.16;
        cell.strata.bed[0].liquid=.001;
        cell.layers[0].drops=cell.layers[0].cloud=.002;
        cell.collectAir();
        wet.world.climate.caves[0].zone[1].skin[cave::Wall].liquid=.1;
        assert(storage::write(path,wet) && storage::read(path,copy));
        const auto& restored=copy.world.climate.cells[2];
        assert(restored.liquid==.7 && restored.poolT==273.16);
        assert(restored.strata.bed[0].liquid==.001 && restored.layers[0].drops==.002);
        assert(copy.world.climate.caves[0].zone[1].skin[cave::Wall].liquid==.1);
        copy.meridian=1.7;
        wet.world.integrate(600); copy.world.integrate(600);
        assert(copy.world.climate.budget().water()==wet.world.climate.budget().water());
        assert(restored.liquid==cell.liquid && restored.poolT==cell.poolT && restored.gas==cell.gas);
        assert(copy.world.climate.caves[0].liquid()==wet.world.climate.caves[0].liquid());
    }
    assert(storage::write(path,original));
    original.world.advance();
    original.world.paused=true;
    assert(storage::write(path,original));
    Save b;
    assert(storage::read(path,b));
    assert(b.mode==original.mode && b.camera.x==original.camera.x &&
           b.camera.span==original.camera.span && b.camera.shift==original.camera.shift);
    b.world.advance();
    assert(b.world.ticks==201 && b.world.paused && b.world.climate.cells[0].gas==original.world.climate.cells[0].gas && b.temperature(0)==original.temperature(0));
    b.world.paused=original.world.paused=false;
    assert(b.world.climate.caves[0].zone[0].test.remaining>0.);
    b.meridian=1.23;
    for(int i=0;i<30;++i) { b.world.advance(); original.world.advance(); }
    assert(b.world.climate.caves[0].zone[0].test.remaining==0.);
    // The cameras now look at different places. Compare the same physical cells.
    for(int i=0;i<cellCount;++i) {
        const auto& live=original.world.climate.cells[i];
        const auto& resumed=b.world.climate.cells[i];
        assert(live.gas==resumed.gas && live.ground==resumed.ground && live.subsurface.t==resumed.subsurface.t);
        std::vector<double> left,right;
        storage::geology(live,[&](double v){left.push_back(v);});
        storage::geology(resumed,[&](double v){right.push_back(v);});
        assert(left==right);
    }
    checkAccounts(original.world);
    assert(original.world.climate.archive.recent.values==b.world.climate.archive.recent.values);
    std::vector<double> memory,loaded;
    storage::material(original.world.climate,[&](double v){memory.push_back(v);});
    storage::material(b.world.climate,[&](double v){loaded.push_back(v);});
    storage::walls(original.world.climate,[&](double v){memory.push_back(v);});
    storage::walls(b.world.climate,[&](double v){loaded.push_back(v);});
    assert(memory==loaded);
    memory.clear(); loaded.clear();
    storage::phases(original.world.climate,[&](double v){memory.push_back(v);});
    storage::phases(b.world.climate,[&](double v){loaded.push_back(v);});
    assert(memory==loaded);
    assert(b.world.climate.cells[cellIndex(originLon,0.)].strata.work>0.);
    assert(initial!=b.world.climate.caves[0].zone[1].skin[cave::Wall].t);
    for(int id=0;id<caveCount;++id) {
        const auto& a=original.world.climate.caves[id];
        const auto& fromDisk=b.world.climate.caves[id];
        std::vector<double> left,right;
        storage::interior(a,[&](double v){left.push_back(v);});
        storage::interior(fromDisk,[&](double v){right.push_back(v);});
        assert(left==right);
    }
    auto before=b.world.ticks;
    // Damage, truncate, extend and reject a malformed file without applying it.
    auto damage=[&](size_t offset){
        std::fstream f(path,std::ios::in|std::ios::out|std::ios::binary);
        f.seekp(std::streamoff(offset));
        f.put(char(0x7d));
        f.close();
        assert(!storage::read(path,b) && b.world.ticks==before);
        assert(storage::write(path,original));
    };
    damage(4); damage(122); damage(storage::bytes-10); damage(storage::bytes);
    fs::resize_file(path,16);
    assert(!storage::read(path,b));
    assert(fs::remove(path));
    auto& zone=b.world.climate.caves[0].zone[0];
    zone.test.remaining=-1.;
    assert(!storage::write(path,b));
    zone.test.remaining=0.;
    const auto inner=zone.skin[0].inner;
    zone.skin[0].inner=std::numeric_limits<double>::quiet_NaN();
    assert(!storage::write(path,b));
    zone.skin[0].inner=inner;
    auto& last=b.world.climate.cells.back();
    const auto good=last;
    last.liquid=-1.;
    assert(!storage::write(path,b));
    last=good;
    last.frost.water.t[11]=-1.;
    assert(!storage::write(path,b));
    last=good;
    last.stones.items[3].core=std::numeric_limits<double>::quiet_NaN();
    assert(!storage::write(path,b));
    last=good;
    b.world.climate.archive.recent.values[0][stats::Mass]=-1.;
    assert(!storage::write(path,b));
    b.world.climate.archive=original.world.climate.archive;
    auto& strata=b.world.climate.cells.back().strata;
    const auto pristine=strata;
    strata.bed[0].kg[soil::Basalt]=-1.;
    assert(!storage::write(path,b));
    strata=pristine;
    strata.bed[8].pore=std::numeric_limits<double>::quiet_NaN();
    assert(!storage::write(path,b));
    strata=pristine;
    strata.bed[0].lens=1000.;
    assert(!storage::write(path,b));
    strata=pristine;
    strata.drive=1u<<soil::beds;
    assert(!storage::write(path,b));
    strata=pristine;
    auto& interior=b.world.climate.caves[1];
    const auto priorCave=interior;
    interior.zone[0].air.gas[N2]=-1.;
    assert(!storage::write(path,b));
    interior=priorCave;
    interior.entry.net=std::numeric_limits<double>::quiet_NaN();
    assert(!storage::write(path,b));
    interior=priorCave;
    interior.zone[2].skin[1].ice=-.01;
    assert(!storage::write(path,b));
    interior=priorCave;
    b.world.climate.cells.back().subsurface.at(soil::n)=std::numeric_limits<double>::quiet_NaN();
    assert(!storage::write(path,b));
    b.world.climate.cells.back().subsurface=original.world.climate.cells.back().subsurface;
    b.camera.x=std::numeric_limits<double>::quiet_NaN();
    assert(!storage::write(path,b));
    assert(!storage::read(path,b));

    Simulation sim;
    original.world.paused=true;
    sim.restore(original.world);
    assert(sim.sample().paused);
    sim.togglePause();
    for(int i=0;i<150 && sim.sample().seconds==original.world.seconds();++i)
        std::this_thread::sleep_for(std::chrono::milliseconds(20));
    sim.togglePause();
    sim.snapshot(b.world);
    assert(b.world.ticks>before && b.world.paused);
    std::this_thread::sleep_for(std::chrono::milliseconds(140));
    assert(sim.sample().seconds==b.world.seconds());

    Detail detail;
    for(int i=0;i<3;++i) detail.record(25);
    assert(detail.threshold(true)>1.1 && detail.threshold(false)==1.1);
    for(int i=0;i<15;++i) detail.record(10);
    assert(detail.threshold(true)==1.1);
    Surface ref,frame;
    assert(ref.resize(768,432) && frame.resize(768,432));
    StoneCache cache;
    Camera camera;
    for(double span:{1.,1.,1.,10.,10.,2.,1.}) {
        camera.span=span;
        camera.pan(5.,2.,432);
        drawLandscape(ref,camera);
        drawLandscape(frame,camera,&cache);
        assert(!memcmp(ref.pixels,frame.pixels,768*432*sizeof(Pixel)));
    }
    assert(cache.hits>0 && cache.misses>0);
    std::puts("Fixed steps, worker, pause, save/restore, invalid saves, adaptive detail and cache passed.");
}
