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
        for(double temp:world.kelvin) assert(temp>0 && temp<400);
    }
    world.speed=3;
    auto ticks=world.ticks;
    world.advance();
    assert(world.ticks==ticks+600);
}

void checkGeography() {
    assert(atlas.load());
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
    // Construct an exact v1 layout, including its checksum and no v2 fields.
    std::vector<char> old(storage::legacyBytes);
    std::ifstream in(path,std::ios::binary);
    in.read(old.data(),std::streamsize(old.size()));
    in.close();
    old[4]=1;
    const auto hash=storage::checksum(old);
    memcpy(old.data()+old.size()-4,&hash,4);
    std::ofstream out(path,std::ios::binary|std::ios::trunc);
    out.write(old.data(),std::streamsize(old.size()));
    out.close();
    assert(storage::read(path,dst) && dst.world.meridian<0 && !dst.orbit.enabled);
    assert(dst.world.ticks==src.world.ticks && dst.world.kelvin==src.world.kelvin);
    assert(std::filesystem::remove(path));
}
int main() {
    checkOrbit();
    checkGeography();
    checkSave();
    std::puts("MOLA, globe picking, solar day, orbit, seasons, polar light, v0.5 saves passed.");
}
