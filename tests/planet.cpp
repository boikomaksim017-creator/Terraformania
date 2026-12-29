#include "../src/save.hpp"
#include "../src/globe.hpp"
#include "../src/ground.hpp"
#include <cassert>
#include <cstdio>
#include <string>

using namespace mars;
void checkOrbit() {
    Sun zero;
    assert(fabs(zero.declination)<1.e-12 && fabs(zero.hour(originLon)-12)<1.e-10);
    assert(fabs(spin(sidereal))<1.e-10 && fabs(spin(sidereal/2)-tau/2)<1.e-10);
    assert(fabs(Sun(solSeconds/4).hour(originLon)-18.)<.02);
    assert(fabs(Sun(solSeconds/2).hour(originLon)-12.)>11.9);
    const double summer=seasonTime(90*deg),winter=seasonTime(270*deg);
    assert(fabs(Sun(summer).declination-obliquity)<1.e-12);
    assert(fabs(Sun(winter).declination+obliquity)<1.e-12);
    assert(fabs(Sun(year).declination)<1.e-12);
    assert(Sun(seasonTime(perihelion)).flux>1.44*Sun(seasonTime(perihelion-tau*.5)).flux);
    for(int i=0;i<48;++i) {
        double angle=tau*i/48.;
        const Vec polar=radial(angle,80*deg);
        assert(polar.dot(Sun(summer).dir)>0 && polar.dot(Sun(winter).dir)<0);
    }
    const double autumn=seasonTime(180*deg);
    std::printf("Northern seasons: %.2f / %.2f / %.2f / %.2f sols.\n",
        summer/solSeconds,(autumn-summer)/solSeconds,(winter-autumn)/solSeconds,(year-winter)/solSeconds);
    assert(summer>190*solSeconds && summer<197*solSeconds && (winter-autumn)<146*solSeconds);
    World world;
    for(int k=1;k<=4;++k) {
        world.nextSeason();
        const Sun sun(world.seconds());
        assert(sun.season(.4)==k%4 && sun.season(-.4)==(k+2)%4);
        for(const auto& cell:world.climate.cells) assert(cell.valid());
    }
    world.speed=3;
    auto ticks=world.ticks;
    world.advance();
    assert(world.ticks==ticks+600);
}

void checkGeography() {
    assert(atlas.elevation(226.2*deg,18.65*deg)>19000.);
    assert(atlas.elevation(70.*deg,-42.*deg)<-5000.);
    assert(atlas.elevation(0.,0.)==atlas.elevation(tau,0.));
    const auto anchor=Track().at(0.);
    assert(fabs(anchor.latitude()/deg-17.328125)<1.e-9);
    assert(fabs(anchor.longitude()-originLon)<1.e-10);
    Orbit view;
    Vec site{};
    for(double lat:{-90.,-45.,0.,55.,90.}) {
        const double seconds=12345.;
        Vec goal=radial(1.,lat*deg);
        view.center(goal,seconds);
        const GlobeView g(view,seconds,900,600);
        assert(g.pick(450,300,site) && goal.dot(site)>.99999999);
        assert(!g.pick(1,1,site));
        atlas.select(1.);
        const auto place=Track(1.).at(wrap(lat*deg*radius));
        assert(place.dot(goal)>.99999999);
        assert(fabs(measuredHeight(0.)-measuredHeight(length))<1.e-8);
        if(fabs(lat)<90.) assert(fabs(measuredHeight(wrap(lat*deg*radius))-atlas.elevation(1.,lat*deg))<1.);
    }
    Surface s;
    assert(s.resize(480,270));
    Camera c;
    c.span=1.;
    StoneCache cache;
    drawLandscape(s,c,&cache);
    atlas.select(-1.);
    drawLandscape(s,c,&cache);
    assert(!cache.hits && measuredHeight(0)==heights[0]);
    Orbit globe;
    drawGlobe(s,globe,0);
    auto centre=s.pixels[135*s.w+240];
    assert(centre!=s.pixels[0]);
    drawGlobe(s,globe,sidereal*.25);
    assert(centre!=s.pixels[135*s.w+240]);
    Sun day(0),night(solSeconds/2);
    drawLandscape(s,c,nullptr,1.1,&day);
    auto noon=s.pixels[300];
    drawLandscape(s,c,nullptr,1.1,&night);
    assert((noon>>16)>(s.pixels[300]>>16)+40);
}

void checkSave() {
    auto path=std::filesystem::temp_directory_path()/("mars6-"+
        std::to_string(std::chrono::steady_clock::now().time_since_epoch().count())+".mars");
    Save src,dst;
    src.orbit={true,2.,-.8,1.75};
    src.world.speed=2;
    src.world.changeTrack(1.7);
    src.world.advance();
    assert(storage::write(path,src) && storage::read(path,dst));
    assert(dst.orbit.enabled && dst.orbit.zoom==1.75 && dst.orbit.longitude==2. && dst.orbit.latitude==-.8);
    assert(dst.world.meridian==1.7 && dst.world.speed==2);
    for(uint32_t version:{1u,2u,3u,4u}) {
        // Recreate the packed v0.5 through v0.8.0 layouts, including the checksum.
        std::vector<char> old;
        auto put=[&](auto v){
            const auto p=reinterpret_cast<const char*>(&v);
            old.insert(old.end(),p,p+sizeof(v));
        };
        put(storage::magic); put(version); put(uint32_t(count));
        put(uint32_t(src.mode)); put(uint32_t(0)); put(src.world.ticks);
        put(src.camera.x); put(src.camera.span); put(src.camera.shift);
        if(version<3) for(int i=0;i<count;++i) put(201.);
        if(version>=2) {
            put(uint32_t(1)); put(uint32_t(2)); put(1.7);
            put(2.); put(-.8); put(1.75);
        }
        if(version>=3) {
            put(uint32_t(gridW)); put(uint32_t(gridH)); put(uint32_t(gasCount));
            for(int i=0;i<cellCount;++i) {
                Column c=src.world.climate.cells[i];
                if(version==4) { storage::visit(c,put); continue; }
                const auto& s=grid()[i];
                const double lat=s.normal.latitude()/deg;
                const double oldCap=smooth((fabs(lat)-77.)/5.)*
                    smooth(.54+(s.elevation*.001+(lat>0 ? 3.75 : -3.25))*1.35);
                c.ice=densityIce*oldCap*(lat>0 ? 700. : 850.)+.35;
                storage::visit(c,put);
            }
        }
        if(version==4) {
            for(const auto& c:src.world.climate.cells) { put(c.loss); put(c.core); }
            for(double height:src.world.climate.sheet.h) put(height);
        }
        put(uint32_t(0));
        const auto hash=storage::checksum(old);
        memcpy(old.data()+old.size()-4,&hash,4);
        std::ofstream out(path,std::ios::binary|std::ios::trunc);
        out.write(old.data(),std::streamsize(old.size()));
        out.close();
        assert(storage::read(path,dst) && dst.orbit.enabled==(version>=2));
        assert(dst.world.ticks==src.world.ticks);
        if(version<3) assert(dst.world.temperature(0)==201.);
        else {
            const auto& c=dst.world.climate;
            assert(c.cells[0].gas==src.world.climate.cells[0].gas);
            assert(c.cells[0].bulk>densityIce*1000);
            if(version==3) assert(fabs(c.cells[0].ice-.35)<1.e-7);
            else {
                assert(c.cells[0].ice==src.world.climate.cells[0].ice);
                assert(c.sheet.h==src.world.climate.sheet.h);
                assert(c.cells[0].minGround==c.cells[0].ground);
            }
            assert(c.sheet.h[0]==atlas.polar[0]);
        }
        assert(storage::write(path,dst));
        auto backup=path; backup+=(version==4 ? ".pre-0.8.1" : version==3 ? ".pre-0.8" : ".pre-0.7");
        assert(std::filesystem::file_size(backup)==old.size() && std::filesystem::remove(backup));
    }
    assert(std::filesystem::remove(path));
}
int main() {
    assert(atlas.load());
    checkOrbit();
    checkGeography();
    checkSave();
    std::puts("MOLA, globe picking, solar day, orbit, seasons, polar light, v0.5 to v0.8.0 saves passed.");
}
