#include "../src/save.hpp"
#include "../src/ground.hpp"
#include <cassert>
#include <cstdio>
#include <limits>
#include <string>

using namespace mars;
namespace fs=std::filesystem;
static void checkCaveExchange(World& w) {
    const auto& cave=caverns().front();
    auto column=w.climate.at(cave.site);
    auto& lower=column.layers.front();
    lower.temperature=232.;
    const soil::Contact contact(cave.axisDepth());
    column.subsurface.t.fill(220.);
    column.collectAir();
    CaveState state{161.,0.};
    const double area=50.*cave.walls();
    auto balance=[&](double flux) {
        const auto air=lower;
        const auto rock=column.subsurface;
        const double initial=column.strata.water();
        const auto m=column.medium(207.);
        const auto before=column;
        const auto old=state;
        state.exchange(cave,column,area,flux,3600.,m);
        const double mass=state.frost-old.frost;
        assert(fabs(mass+(lower.gas[Vapour]-air.gas[Vapour]+(column.strata.water()-initial))*50.)<1.e-9);
        double stored=0.;
        for(int i=1;i<=soil::n;++i) {
            const double change=column.subsurface.at(i)-rock.at(i);
            if(i!=contact.a && i!=contact.a+1 && soil::bedAt(i)!=soil::layer(cave.axisDepth())) assert(change==0.);
            stored+=m.heat[i]*change;
        }
        const int j=soil::layer(cave.axisDepth());
        stored+=soil::waterCp*column.meanBed(j)*(column.strata.bed[j].vapour-before.strata.bed[j].vapour);
        const double heat=CaveState::capacity*(state.wall-old.wall)-mass*latentH2O+
            soil::waterCp*(state.frost*state.wall-old.frost*old.wall)+50.*(stored+lower.heat()-air.heat());
        assert(fabs(heat-3600.*flux*cave.aperture()/cave.walls())<2.e-4);
        assert(state.valid() && lower.gas[Vapour]>=0.);
        column.collectAir();
    };
    balance(0.);
    assert(state.frost>0. && state.wall>161. && lower.temperature<232. && contact.temperature(column.subsurface)<220.);
    state.wall=260.;
    balance(80.);
    assert(state.frost==0.);
    auto budget=w.climate.budget();
    w.climate.caves[0].frost=1.;
    assert(fabs((w.climate.budget().water()-budget.water())-cave.walls())<2000.);
    w.climate.caves[0].frost=0.;
}
int main() {
    // Match separate runs, pauses and continuation from a saved simulation.
    assert(atlas.load());
    Save original;
    checkCaveExchange(original.world);
    const auto initial=original.world.climate.caves[0].wall;
    original.world.climate.cells[cellIndex(originLon,0.)].strata.drive=5;
    const auto t0=original.world.temperature(0),t1=original.world.temperature(length*.5);
    original.camera.span=1.5;
    original.camera.shift=.21;
    original.camera.x=length-.1;
    original.mode=ScaleMode::grid;
    for(int i=0;i<200;++i) original.world.advance();
    assert(original.world.temperature(0)>t0 && original.world.temperature(length*.5)<t1);
    assert(original.world.index(original.camera.x)==0);
    const auto path=fs::temp_directory_path()/("mars-test-"+
        std::to_string(std::chrono::steady_clock::now().time_since_epoch().count())+".mars");
    assert(storage::write(path,original));
    original.world.advance();
    original.world.paused=true;
    assert(storage::write(path,original));
    Save b;
    assert(storage::read(path,b));
    assert(b.mode==original.mode && b.camera.x==original.camera.x &&
           b.camera.span==original.camera.span && b.camera.shift==original.camera.shift);
    b.world.advance();
    assert(b.world.ticks==201 && b.world.paused && b.world.climate.cells[0].gas==original.world.climate.cells[0].gas && b.world.temperature(0)==original.world.temperature(0));
    b.world.paused=original.world.paused=false;
    for(int i=0;i<10;++i) { b.world.advance(); original.world.advance(); }
    assert(b.world.climate.cells[0].gas==original.world.climate.cells[0].gas && b.world.temperature(0)==original.world.temperature(0));
    for(int i=0;i<cellCount;++i) {
        const auto& live=original.world.climate.cells[i];
        const auto& resumed=b.world.climate.cells[i];
        assert(live.subsurface.t==resumed.subsurface.t);
        std::vector<double> left,right;
        storage::geology(live,[&](double v){left.push_back(v);});
        storage::geology(resumed,[&](double v){right.push_back(v);});
        assert(left==right);
    }
    assert(b.world.climate.cells[cellIndex(originLon,0.)].strata.work>0.);
    assert(initial!=b.world.climate.caves[0].wall);
    for(int id=0;id<caveCount;++id) {
        const auto& a=original.world.climate.caves[id];
        const auto& fromDisk=b.world.climate.caves[id];
        assert(a.wall==fromDisk.wall && a.frost==fromDisk.frost);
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
    b.world.climate.caves[1].frost=-.01;
    assert(!storage::write(path,b));
    b.world.climate.caves[1].frost=0.;
    b.world.climate.cells.back().subsurface.at(soil::n)=std::numeric_limits<double>::quiet_NaN();
    assert(!storage::write(path,b));
    b.world.climate.cells.back().subsurface=original.world.climate.cells.back().subsurface;
    b.camera.x=std::numeric_limits<double>::quiet_NaN();
    assert(!storage::write(path,b));
    assert(!storage::read(path,b));

    Simulation sim;
    original.world.paused=true;
    sim.restore(original.world);
    assert(sim.sample(start).paused);
    sim.togglePause();
    for(int i=0;i<150 && sim.sample(start).seconds==original.world.seconds();++i)
        std::this_thread::sleep_for(std::chrono::milliseconds(20));
    sim.togglePause();
    sim.snapshot(b.world);
    assert(b.world.ticks>before && b.world.paused);
    std::this_thread::sleep_for(std::chrono::milliseconds(140));
    assert(sim.sample(start).seconds==b.world.seconds());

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
