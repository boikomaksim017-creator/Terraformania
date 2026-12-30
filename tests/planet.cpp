#include "../src/platform/resources.hpp"
#include "../src/storage/save.hpp"
#include "../src/render/globe.hpp"
#include "../src/render/ground.hpp"
#include <cassert>
#include <chrono>
#include <fstream>
#include <cstdio>
#include <limits>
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
    assert(atlas().elevation(226.2*deg,18.65*deg)>19000.);
    assert(atlas().elevation(70.*deg,-42.*deg)<-5000.);
    assert(atlas().elevation(0.,0.)==atlas().elevation(tau,0.));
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
        selectSection(1.);
        const auto place=Track(1.).at(wrap(lat*deg*radius));
        assert(place.dot(goal)>.99999999);
        assert(fabs(measuredHeight(0.)-measuredHeight(length))<1.e-8);
        if(fabs(lat)<90.) assert(fabs(measuredHeight(wrap(lat*deg*radius))-atlas().elevation(1.,lat*deg))<1.);
    }
    Surface s;
    assert(s.resize(480,270));
    Camera c;
    c.span=1.;
    StoneCache cache;
    drawLandscape(s,c,&cache);
    selectSection(-1.);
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

void checkSpace() {
    for(int id=0;id<2;++id) {
        const auto& m=moons[id];
        const Vec a=m.at(0),b=m.at(m.period);
        const Vec back=radial(b.longitude()+spin(m.period),unit(b).latitude());
        assert(unit(a).dot(back)>1.-1.e-12);
        for(int i=0;i<96;++i) {
            const Vec p=m.at(i*m.period/96.);
            assert(fabs(sqrt(p.dot(p))-m.a)<=m.e*m.a+.01);
            assert(fabs(unit(p).latitude())<=m.tilt+1.e-10);
        }
        // Prograde, yet only Phobos overtakes a point on the surface.
        assert((cross(a,m.at(60.)).z>0)==(id==0));
        for(double startTime:{0.,year*.27,year*.70}) {
            const auto t=nextTransit(uint64_t(startTime/6.),id);
            const Sun sun(6.*t);
            const Sky sky(sun);
            Vec p{};
            assert(t*6.>startTime && t*6.<startTime+year && sky.footprint(id,p));
            assert(sky.transmission(p)>0. && sky.transmission(p)<.999);
            assert(sky.transmission(p*(-1.))==1.);
            if(startTime==0.) {
                assert(Sky(Sun(t*6.+360.)).transmission(p)==1.);
                double losses[cellCount]{};
                eclipseLoss(t*6.,6.,losses);
                const auto j=cellIndex(p.longitude(),p.latitude());
                assert(losses[j]>0. && losses[j]<.03*sun.flux);
            }
        }
        const Sky now(Sun(0.));
        Orbit orbit;
        orbit.zoom=Orbit::overview;
        orbit.latitude=.8;
        auto g=GlobeView(orbit,0.,1280,720);
        Projection onScreen(g,now.centre[id]);
        assert(pickMoon(g,now,onScreen.x,onScreen.y)==id+1);
        orbit.center(unit(now.centre[id])*(-1.),0.);
        g=GlobeView(orbit,0.,1280,720);
        assert(Projection(g,now.centre[id]).hidden(g) && pickMoon(g,now,g.cx,g.cy)!=id+1);
        orbit.target=id+1; orbit.zoom=1.;
        Surface s;
        assert(s.resize(480,320));
        drawGlobe(s,orbit,0.,ScaleMode::hidden);
        assert(s.pixels[160*480+240]!=0x030507 && s.pixels[0]==0x030507);
    }
    assert(blocked({1.,0.,0.},1.,{1.,0.,0.},.1)==1.);
    assert(fabs(overlap(2.,1.,0.)-.25)<1.e-12 && overlap(2.,1.,3.)==0.);
    assert(windFactor(Sun(5.*solSeconds))>4.*windFactor(Sun(3.*solSeconds)));
    const Impact hit(0);
    World w;
    const auto initial=w.climate.budget();
    w.integrate(hit.tick-1,true);
    selectSection(hit.site.longitude());
    const double x=wrap(hit.site.latitude()*radius);
    fields.update(w.climate,Chart::natural);
    const double before=Relief().height(x);
    assert(activeSection.craters.empty());
    w.integrate(1);
    fields.update(w.climate,Chart::natural);
    assert(activeSection.craters.size()==1 && before-Relief().height(x)>.13*hit.diameter);
    const auto after=w.climate.budget();
    assert(after.escaped>1000. && after.stock(O2)<initial.stock(O2));
    assert(fabs(initial.stock(O2)-after.stock(O2)-after.escaped)<300.);
    selectSection(-1.);
    fields.updateTrack();
    assert(activeSection.craters.empty());
    selectSection(hit.site.longitude());
    fields.updateTrack();
    assert(activeSection.craters.size()==1);
    selectSection(-1.);
    fields.updateTrack();
}

static void checkWindSave(const std::filesystem::path& path) {
    Save live,loaded;
    live.world.integrate(7);
    auto& cells=live.world.climate.cells;
    cells.front().wind.front()={3.75,-1.25};
    cells.back().wind.back()={-.125,.5};
    live.world.climate.windPotential=-12345.25;
    assert(storage::write(path,live) && storage::read(path,loaded));
    auto& saved=loaded.world.climate.cells;
    assert(loaded.world.climate.windPotential==-12345.25);
    assert(saved.front().wind.front().east==3.75 && saved.front().wind.front().north==-1.25);
    assert(saved.back().wind.back().east==-.125 && saved.back().wind.back().north==.5);
    // Both velocity and potential must be finite even with a valid checksum.
    // The failed load cannot replace any part of the destination.
    std::vector<char> image;
    const double invalid=std::numeric_limits<double>::quiet_NaN();
    loaded.meridian=1.;
    for(size_t fromEnd:{1u,2u}) {
        assert(storage::encode(live,image));
        memcpy(image.data()+image.size()-4-fromEnd*sizeof(double),&invalid,sizeof(double));
        const auto hash=storage::checksum(image);
        memcpy(image.data()+image.size()-4,&hash,4);
        assert(!storage::decode(image,loaded) && loaded.meridian==1.);
    }
    assert(saved.back().wind.back().north==.5);
    loaded.meridian=live.meridian;
    saved.back().wind.back().north=std::numeric_limits<double>::infinity();
    assert(!storage::write(path,loaded));
    assert(storage::read(path,loaded));
    live.world.integrate(600);
    loaded.world.integrate(600);
    std::vector<char> resumed;
    assert(storage::encode(live,image) && storage::encode(loaded,resumed));
    assert(image==resumed);
}

void checkSave() {
    auto path=std::filesystem::temp_directory_path()/("mars6-"+
        std::to_string(std::chrono::steady_clock::now().time_since_epoch().count())+".mars");
    checkWindSave(path);
    Save src,dst;
    src.orbit={true,2.,-.8,1.75};
    src.world.speed=2;
    src.meridian=1.7;
    src.world.advance();
    assert(storage::write(path,src) && storage::read(path,dst));
    assert(dst.orbit.enabled && dst.orbit.zoom==1.75 && dst.orbit.longitude==2. && dst.orbit.latitude==-.8);
    assert(dst.meridian==1.7 && dst.world.speed==2);
    src.orbit.target=2;
    src.world.integrate(Impact::when(0),true);
    assert(storage::write(path,src) && storage::read(path,dst));
    assert(dst.orbit.target==2 && dst.world.climate.history.impacts==1);
    dst.world.integrate(600); src.world.integrate(600);
    assert(dst.world.climate.history.escaped==src.world.climate.history.escaped);
    assert(dst.world.climate.cells[47].gas==src.world.climate.cells[47].gas);
    dst.world.climate.history.escaped=-1.;
    assert(!storage::write(path,dst));
    for(uint32_t version=1;version<storage::version;++version) {
        // Recreate the packed v0.5 through v0.20.0 layouts, including the checksum.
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
                if(version>=4) { storage::visit(c,put); continue; }
                const auto& s=grid()[i];
                const double lat=s.normal.latitude()/deg;
                const double oldCap=smooth((fabs(lat)-77.)/5.)*
                    smooth(.54+(s.elevation*.001+(lat>0 ? 3.75 : -3.25))*1.35);
                c.ice=densityIce*oldCap*(lat>0 ? 700. : 850.)+.35;
                storage::visit(c,put);
            }
        }
        if(version>=4) {
            for(const auto& c:src.world.climate.cells) { put(c.loss); put(c.core); }
            for(double height:src.world.climate.sheet.h) put(height);
        }
        if(version>=5) for(const auto& c:src.world.climate.cells) storage::thermal(c,put);
        if(version>=6) {
            put(uint32_t(src.orbit.target));
            put(src.world.climate.history.escaped);
            put(src.world.climate.history.start);
        }
        if(version==7) for(int i=0;i<cellCount;++i) { put(.4); put(.2); put(.3); }
        if(version>=8) for(const auto& c:src.world.climate.cells) storage::profile(c,put);
        if(version>=12) for(auto& state:src.world.climate.caves) storage::interior(state,put);
        else if(version>=9) for(int id=0;id<caveCount;++id) { put(197.); put(.003); }
        if(version>=10) for(const auto& c:src.world.climate.cells) storage::depths(c,put);
        if(version>=11) for(const auto& c:src.world.climate.cells) storage::geology(c,put);
        if(version>=13) {
            storage::material(src.world.climate,put);
            const auto& a=src.world.climate.archive;
            const int fields=version<15 ? stats::LegacyFields : stats::Fields;
            storage::putSeries(a.recent,put,fields);
            storage::putSeries(a.annual,put,fields);
            storage::putSeries(a.longTerm,put,fields);
            if(version<15) assert(old.size()==storage::v13Bytes-4);
            if(version>=14) storage::walls(src.world.climate,put);
            if(version>=15) storage::phases(src.world.climate,put);
            if(version>=16) for(const auto& c:src.world.climate.cells) put(c.meter.solarAir);
        }
        put(uint32_t(0));
        const auto hash=storage::checksum(old);
        memcpy(old.data()+old.size()-4,&hash,4);
        std::ofstream out(path,std::ios::binary|std::ios::trunc);
        out.write(old.data(),std::streamsize(old.size()));
        out.close();
        assert(storage::read(path,dst) && dst.orbit.enabled==(version>=2));
        assert(dst.world.ticks==src.world.ticks);
        assert(dst.world.climate.windPotential==0.);
        for(const auto& cell:dst.world.climate.cells)
            for(const auto& w:cell.wind) assert(w.east==0. && w.north==0.);
        if(version==16) for(int i=0;i<cellCount;++i)
            assert(dst.world.climate.cells[i].meter.solarAir==src.world.climate.cells[i].meter.solarAir);
        if(version>=6) {
            assert(dst.orbit.target==src.orbit.target);
            assert(dst.world.climate.history.escaped==src.world.climate.history.escaped);
            assert(dst.world.climate.history.start==src.world.climate.history.start);
        } else assert(dst.world.climate.history.start==1 && dst.world.climate.history.escaped==0.);
        if(version<3) assert(dst.temperature(0)==201.);
        else {
            const auto& c=dst.world.climate;
            assert(c.cells[0].gas==src.world.climate.cells[0].gas);
            assert(c.cells[0].bulk>densityIce*1000);
            if(version==3) assert(fabs(c.cells[0].ice-.35)<1.e-7);
            else {
                assert(c.cells[0].ice==src.world.climate.cells[0].ice);
                assert(c.sheet.h==src.world.climate.sheet.h);
                if(version==4) assert(c.cells[0].minGround==c.cells[0].ground);
                else assert(c.cells[0].minGround==src.world.climate.cells[0].minGround);
            }
            assert(c.sheet.h[0]==atlas().polar[0]);
        }
        assert(storage::write(path,dst));
        if(version>=13) {
            const auto& c=dst.world.climate;
            assert(c.archive.recent.values.size()==src.world.climate.archive.recent.values.size());
            for(size_t n=0;n<c.archive.recent.values.size();++n)
                for(int f=0;f<stats::LegacyFields;++f)
                    assert(c.archive.recent.values[n][f]==src.world.climate.archive.recent.values[n][f]);
            const auto& cell=c.cells[cellIndex(85.5*deg,43.5*deg)];
            assert(cell.strata.ice()==src.world.climate.at(radial(85.5*deg,43.5*deg)).strata.ice());
            for(const auto& cave:c.caves) for(const auto& z:cave.zone) {
                assert(!z.test.installed);
                if(version==13) for(auto& p:z.skin) assert(p.t==p.middle && p.t==p.inner);
            }
        } else if(version==12) {
            const auto& c=dst.world.climate;
            assert(c.caves[17].ice()==src.world.climate.caves[17].ice());
            assert(c.cells[0].stones.items[2].core==src.world.climate.cells[0].strata.stone);
            assert(c.archive.recent.values.size()==1 && c.archive.recent.last()[stats::Time]==dst.world.seconds());
        } else if(version>=9) {
            const auto& c=dst.world.climate;
            assert(c.caves[17].zone[0].skin[cave::Wall].t==197.);
            assert(fabs(c.caves[17].ice()-.003*caverns()[17].walls())<1.e-9);
            const auto prior=src.world.climate.budget(),now=c.budget();
            for(int k=0;k<gasCount;++k) assert(fabs(now.stock(k)-prior.gas[k])<1.e-11*(1.+prior.gas[k]));
            if(version>=10) {
                for(int i=0;i<cellCount;++i) {
                    assert(c.cells[i].subsurface.t==src.world.climate.cells[i].subsurface.t);
                    assert(c.cells[i].strata.valid() && c.cells[i].strata.stone==(version==10 ? c.cells[i].ground : src.world.climate.cells[i].strata.stone));
                }
            } else assert(c.cells[0].subsurface.at(soil::n)>c.cells[0].core);
            Save resumed;
            assert(storage::read(path,resumed));
            resumed.world.integrate(600); dst.world.integrate(600);
            assert(resumed.world.climate.cells[0].subsurface.t==dst.world.climate.cells[0].subsurface.t);
        }
        constexpr const char* suffixes[]={nullptr,".pre-0.7",".pre-0.7",".pre-0.8",".pre-0.8.1",
            ".pre-0.9",".pre-0.10",".pre-0.11",".pre-0.12",".pre-0.13",".pre-0.14",".pre-0.15",
            ".pre-0.17",".pre-0.18",".pre-0.19",".pre-0.20",".pre-0.21"};
        static_assert(sizeof(suffixes)/sizeof(*suffixes)==storage::version);
        auto backup=path;
        backup+=suffixes[version];
        if(version==16) {
            std::ifstream copy(backup,std::ios::binary);
            std::vector<char> bytes(old.size());
            assert(copy.read(bytes.data(),std::streamsize(bytes.size())) && bytes==old);
        }
        assert(std::filesystem::file_size(backup)==old.size() && std::filesystem::remove(backup));
    }
    assert(std::filesystem::remove(path));
}
int main() {
    assert(loadPlanet());
    checkOrbit();
    checkGeography();
    checkSpace();
    checkSave();
    std::puts("MOLA, globe picking, solar day, orbit, seasons, transits, impacts, solar wind, v0.5 to v0.20.0 saves and wind restore passed.");
}
