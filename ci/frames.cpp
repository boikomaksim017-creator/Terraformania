// Render with the game's camera, terrain and scale code, without desktop capture.
#define NOMINMAX
#include "../src/platform/resources.hpp"
#include <windows.h>
#include <algorithm>
using std::min;
using std::max;
#include <gdiplus.h>
#undef min
#undef max
#include <cstdio>
#include "../src/render/d3d.hpp"
#include "../src/sim/core/world.hpp"
#include "../src/ui/panel.hpp"

int main() {
    Gdiplus::GdiplusStartupInput input;
    ULONG_PTR token=0;
    if(Gdiplus::GdiplusStartup(&token,&input,nullptr)!=Gdiplus::Ok) return 1;
    // Windows GDI+ PNG encoder.
    const CLSID png={0x557cf406,0x1a04,0x11d3,{0x9a,0x73,0,0,0xf8,0x1e,0xf3,0x2e}};
    using namespace mars;
    Camera camera;
    Surface view,reference;
    if(!loadPlanet()) return 10;
    World initial,daily,calendar;
    daily.integrate(uint64_t(solSeconds/6.));
    const int windLevel=4;
    const Vec windSite=radial(85.5*deg,43.5*deg);
    {
        const probe::Scale scale(probe::Field::wind);
        for(double speed:{0.,.1,1.,35.,100.,windMax,2.*windMax})
            if(fabs(scale.label(scale.position(speed))-speed)>1.e-10) return 41;
        if(fabs(windBearing({1.,0.})-90.)>1.e-10 || fabs(windBearing({0.,-1.})-180.)>1.e-10 ||
           fabs(windBearing({-1.,0.})-270.)>1.e-10 || fabs(windBearing({0.,1.}))>1.e-10) return 42;
        if(std::none_of(daily.climate.cells.begin(),daily.climate.cells.end(),
             [](const Column& c){ return c.wind.front().speed()>0.; })) return 43;
        for(int j=0;j<layerCount;++j) {
            fields.update(daily.climate,Chart::wind,daily.seconds(),true,j);
            for(int i=0;i<cellCount;++i) {
                const double speed=daily.climate.cells[i].wind[j].speed();
                if(fabs(fields.sample(grid()[i].normal).value-saturate(scale.position(speed)))>1.e-6) return 46;
            }
        }
    }
    calendar.nextSeason();
    const auto summer=calendar.climate;
    calendar.nextSeason();
    calendar.nextSeason();
    const auto& winter=calendar.climate;
    DirectRenderer gpu;
    if(!gpu.init(nullptr,D3D_DRIVER_TYPE_WARP)) {
        std::puts("Could not start Direct3D 11 WARP");
        return 4;
    }
    struct Scene { const wchar_t* name; int width,height; double span; ScaleMode mode; double time; double lat; Chart chart=Chart::natural; int target=0; };
    double slopeTime=seasonTime(31.6*deg);
    slopeTime+=(11.35-Sun(slopeTime).hour(32.99*deg))*solSeconds/24.;
    double siteTime=seasonTime(33.1*deg);
    siteTime+=(10.+37./60.-Sun(siteTime).hour(267.13*deg))*solSeconds/24.;
    World site;
    site.integrate(uint64_t(round(siteTime/6.)),true);
    const double transit=6.*nextTransit(0,0);
    const Impact first(0);
    const Scene scenes[]={
        {L"orbits.png",1440,900,0,ScaleMode::ruler,0,48,Chart::natural,-1},
        {L"phobos.png",1280,800,0,ScaleMode::ruler,0,17,Chart::natural,1},
        {L"deimos.png",1280,800,0,ScaleMode::ruler,0,17,Chart::natural,2},
        {L"transit.png",1280,800,0,ScaleMode::ruler,transit,0,Chart::natural,-2},
        {L"planet.png",1440,960,0,ScaleMode::hidden,0,12},
        {L"rotation.png",1440,960,0,ScaleMode::hidden,sidereal*.25,12},
        {L"north.png",1200,820,0,ScaleMode::hidden,seasonTime(90*deg),74},
        {L"south.png",1200,820,0,ScaleMode::hidden,seasonTime(270*deg),-74},
        {L"temperature.png",1200,820,0,ScaleMode::hidden,daily.seconds(),12,Chart::temperature},
        {L"pressure.png",1200,820,0,ScaleMode::hidden,daily.seconds(),12,Chart::pressure},
        {L"humidity.png",1200,820,0,ScaleMode::hidden,daily.seconds(),12,Chart::humidity},
        {L"clouds.png",1200,820,0,ScaleMode::hidden,daily.seconds(),12,Chart::clouds},
        {L"radiation.png",1200,820,0,ScaleMode::hidden,daily.seconds(),12,Chart::balance},
        {L"wind.png",1200,820,0,ScaleMode::hidden,daily.seconds(),12,Chart::wind},
        {L"soil.png",1200,820,0,ScaleMode::hidden,daily.seconds(),12,Chart::soil},
        {L"water.png",1200,820,0,ScaleMode::hidden,seasonTime(90*deg),74,Chart::water},
        {L"buried.png",1200,820,0,ScaleMode::hidden,daily.seconds(),47,Chart::buried},
        {L"dry.png",1200,820,0,ScaleMode::hidden,seasonTime(270*deg),74,Chart::dry},
        {L"terrain.png",960,480,camera.span,ScaleMode::grid,0,0},
        {L"twilight.png",960,480,camera.span,ScaleMode::grid,.055*solSeconds,0},
        {L"night.png",960,480,camera.span,ScaleMode::grid,.5*solSeconds,0},
        {L"rocks.png",1280,720,10,ScaleMode::ruler,0,0},
        {L"closeup.png",1100,640,Camera::minSpan,ScaleMode::grid,0,0},
        {L"ice.png",1100,640,2400.,ScaleMode::grid,seasonTime(90*deg),90},
        {L"sharad.png",1440,810,2650.,ScaleMode::ruler,seasonTime(90*deg),81.01},
        {L"marsis.png",1440,810,6400.,ScaleMode::ruler,seasonTime(270*deg),-85.90},
        {L"shadows.png",1450,760,1.,ScaleMode::ruler,slopeTime,-68.21},
        {L"ice-margin.png",1712,896,2.49,ScaleMode::ruler,.16*solSeconds,69},
        {L"cave.png",1280,800,caverns()[0].span(),ScaleMode::ruler,0,0,Chart::natural,-4},
        {L"talus.png",1100,640,1.,ScaleMode::ruler,0,0,Chart::natural,-5},
        {L"impact.png",1280,800,first.diameter*1.22,ScaleMode::ruler,first.tick*6.,0,Chart::natural,-3}
    };
    int result=0;
    for(const auto& scene:scenes) {
        if(!reference.resize(scene.width,scene.height)) { result=2; break; }
        const Sun sun(scene.time);
        if(scene.time==seasonTime(90*deg)) fields.update(summer,scene.chart);
        else if(scene.time==seasonTime(270*deg)) fields.update(winter,scene.chart);
        else if(scene.time==daily.seconds()) fields.update(daily.climate,scene.chart,scene.time);
        else {
            auto snapshot=initial;
            snapshot.integrate(uint64_t(scene.time/6.),true);
            fields.update(snapshot.climate,scene.chart);
        }
        if(scene.span==0.) {
            Orbit orbit;
            orbit.latitude=scene.lat*deg;
            if(fabs(scene.lat)>60.) orbit.longitude=sun.dir.longitude()+spin(scene.time)+45*deg;
            if(scene.target==-1) orbit.zoom=Orbit::overview;
            if(scene.target>0) {
                orbit.target=scene.target;
                orbit.longitude=positive(MoonView(orbit,sun,1,1).light.longitude()+53*deg);
            }
            if(scene.target==-2) {
                Vec siteNormal{};
                if(!Sky(sun).footprint(0,siteNormal)) return 14;
                orbit.center(siteNormal,scene.time);
                orbit.zoom=Orbit::maxZoom;
            }
            drawGlobe(reference,orbit,scene.time,scene.mode);
            probe::Instruments tools;
            if(scene.chart==Chart::wind) {
                orbit.enabled=true;
                tools.prepare(scene.width,scene.height,daily.climate,orbit,camera,scene.time,scene.time);
                if(tools.canvas.hud.empty()) return 44;
                tools.canvas.paint(reference,tools.canvas.hud);
            }
            if(!gpu.globe(scene.width,scene.height,orbit,scene.time,scene.mode,&tools.canvas)) return 11;
        } else {
            if(scene.lat==90.) { selectSection(0.); camera.x=length*.25; }
            if(scene.lat==81.01 || scene.lat==-85.90) {
                selectSection((scene.lat>0 ? 357.82 : 1.)*deg);
                camera.x=wrap(scene.lat*deg*radius);
                camera.shift=-.295;
            }
            if(scene.lat==-68.21) {
                selectSection(32.99*deg);
                camera.x=wrap(scene.lat*deg*radius);
                camera.shift=-.09;
            }
            if(scene.lat==69.) {
                // Reproduce the reported margin independently of season drift.
                selectSection(168.18*deg);
                camera.x=69.*deg*radius+.28;
                camera.shift=-.10;
                std::fill(fields.thick.begin(),fields.thick.end(),Deposit{});
                for(int i=0;i<cellCount;++i)
                    fields.depth[i]=i/gridW<7 ? Deposit{.01f,.045f} : Deposit{};
            }
            if(scene.target==-4 || scene.target==-5) {
                const auto& cave=caverns()[0];
                selectSection(cave.site.longitude());
                camera.x=wrap(cave.site.latitude()*radius);
                camera.shift=scene.target==-4 ? -.30 : 0.;
                if(!cavityAt(camera.x).open()) return 18;
            }
            if(scene.target==-3) {
                selectSection(first.site.longitude());
                camera.x=wrap(first.site.latitude()*radius);
                camera.shift=-.07;
            }
            fields.updateTrack();
            if(scene.target==-3 && activeSection.craters.empty()) return 15;
            camera.span=scene.span;
            drawLandscape(reference,camera,nullptr,1.1,&sun);
            drawScale(reference,camera,scene.mode);
            if(!gpu.render(scene.width,scene.height,camera,ScaleMode::hidden,96,sun)) return 5;
            const unsigned builds=gpu.builds;
            if(!gpu.render(scene.width,scene.height,camera,scene.mode,96,sun) || gpu.builds!=builds) return 6;
        }
        if(!gpu.readback(view) || reference.w!=view.w || reference.h!=view.h) return 6;
        // Allow subpixel coverage and UNORM rounding. Check the rock band and
        // overlay against the software reference, not just for non-blank PNGs.
        double error=0;
        int outliers=0;
        const int area=view.w*view.h;
        for(int i=0;i<area;++i) {
            int worst=0;
            for(int bit=0;bit<24;bit+=8) {
                int delta=abs(int((view.pixels[i]>>bit)&255)-int((reference.pixels[i]>>bit)&255));
                error+=delta;
                worst=std::max(worst,delta);
            }
            if(worst>12) ++outliers;
        }
        error/=3.*area;
        std::printf("D3D11 WARP vs CPU: mean %.4f, %d/%d pixels above 12 levels.\n",error,outliers,area);
        // The left end of the ruler must be opaque even at orbital zoom.
        const Pixel origin=view.pixels[(view.h-24)*view.w+24]&0xffffff;
        if(scene.span && origin!=0xfff6e5) { std::printf("Missing ruler: %x\n",origin); result=9; }
        if(error>1.8 || outliers>area/500) result=7;
        Gdiplus::Bitmap frame(view.w,view.h,view.w*4,PixelFormat32bppRGB,
                              reinterpret_cast<BYTE*>(view.pixels));
        if(frame.Save(scene.name,&png,nullptr)!=Gdiplus::Ok) { result=3; break; }
        std::printf("%ls %dx%d\n",scene.name,view.w,view.h);
    }
    if(!result && (!gpu.cache.misses || gpu.builds!=11)) result=8;
    // Replay one local sol at the reported site. Only the test checks
    // the sign reversal for this location and season. The solver has
    // neither time-of-day rules nor a prescribed temperature gradient.
    World evening;
    const Vec location=radial(91.07*deg,11.79*deg);
    double instant=seasonTime(211.1*deg);
    for(int i=0;i<3;++i)
        instant+=remainder(19.95-Sun(instant).hour(location.longitude()),24.)*solSeconds/24.;
    auto soilPanel=[&](const wchar_t* name,Vec p,int depth,int caveId,int bed=-1,int room=-1) {
        Gdiplus::Bitmap panel(panelWidth,panelHeight,PixelFormat32bppRGB);
        fields.update(evening.climate,Chart::natural);
        {
            Gdiplus::Graphics graphics(&panel);
            HDC dc=graphics.GetHDC();
            if(!dc) return false;
            drawPanel(dc,evening.climate,p,0,Chart::natural,evening.seconds(),depth,caveId,bed,room);
            graphics.ReleaseHDC(dc);
        }
        return panel.Save(name,&png,nullptr)==Gdiplus::Ok;
    };
    for(int minutes:{270,630,780,1098,1197}) {
        const double hour=minutes/60.;
        double when=instant+(hour-19.95)*solSeconds/24.;
        for(int i=0;i<5;++i)
            when+=remainder(hour-Sun(when).hour(location.longitude()),24.)*solSeconds/24.;
        const auto tick=uint64_t(round(when/6.));
        if(tick<=evening.ticks) return 14;
        evening.integrate(tick-evening.ticks,true);
        const auto point=evening.climate.local(location,evening.seconds());
        if(!point.valid()) return 15;
        const auto firstAir=layerAt(point,0),fourthAir=layerAt(point,3);
        std::printf("Vertical profile %02d:%02d ground %.2f C, %.1f m %.2f C, %.1f m %.2f C\n",
                    minutes/60,minutes%60,point.ground-273.15,firstAir.centre,
                    firstAir.temperature-273.15,fourthAir.centre,fourthAir.temperature-273.15);
        std::printf("Soil at 1 cm %.2f C, 5 cm %.2f C, 10 cm %.2f C, 500 m %.2f C\n",
                    point.subsurface.at(3)-273.15,point.subsurface.at(7)-273.15,
                    point.subsurface.at(soil::tenCm)-273.15,point.subsurface.at(soil::n)-273.15);
        if(minutes==270 && !soilPanel(L"cave-hall.png",caverns()[0].site,-1,0,-1,1)) return 23;
        if(minutes==1197 && !soilPanel(L"cave-gallery.png",caverns()[0].site,-1,0,-1,0)) return 24;
        if(minutes==270 && !soilPanel(L"depth-night.png",location,soil::tenCm,-1)) return 18;
        if(minutes==780 && !soilPanel(L"depth-day.png",location,soil::tenCm,-1)) return 19;
        if(minutes==1197 && !soilPanel(L"depth-cave.png",caverns()[0].site,soil::n,0)) return 20;
        if(minutes==780 && firstAir.temperature<=fourthAir.temperature) return 16;
        if(minutes==1197 && firstAir.temperature>=fourthAir.temperature) return 17;
    }
    if(!soilPanel(L"geology.png",radial(85.5*deg,43.5*deg),-1,-1,9)) return 21;
    if(!soilPanel(L"matrix.png",location,-1,-1,0)) return 22;
    for(int shot=0;shot<10;++shot) {
        const bool glacier=shot==1,cycle=shot==2 || shot>=4;
        Gdiplus::Bitmap panel(panelWidth,panelHeight,PixelFormat32bppRGB);
        {
            Gdiplus::Graphics graphics(&panel);
            HDC dc=graphics.GetHDC();
            if(!dc) return 12;
            const auto chart=shot==9 ? Chart::buried : shot==3 ? Chart::natural : cycle ? Chart::temperature : glacier ? Chart::water : Chart::humidity;
            const auto& climate=shot>=6 ? evening.climate : cycle ? site.climate : glacier ? summer : daily.climate;
            fields.update(climate,chart);
            const Vec p=shot==9 ? radial(85.5*deg,43.5*deg) : shot>=6 ? location : shot==4 ? radial(227.125*deg,17.375*deg) :
                        shot==5 ? radial(227.875*deg,15.125*deg) :
                        cycle ? radial(267.13*deg,1.6*deg) :
                        glacier ? radial(357.82*deg,81.01*deg) : radial(270.*deg,12.*deg);
            const int layer=shot==8 ? 7 : shot==7 ? 3 : shot==2 ? 1 : 0;
            const double moment=shot>=6 ? evening.seconds() : cycle ? siteTime : glacier ? seasonTime(90*deg) : daily.seconds();
            drawPanel(dc,climate,p,layer,chart,moment);
            graphics.ReleaseHDC(dc);
        }
        if(panel.Save(shot==9 ? L"buried-legend.png" : shot==8 ? L"upper.png" : shot==7 ? L"aloft.png" : shot==6 ? L"evening.png" : shot==4 ? L"olympus.png" : shot==5 ? L"slope.png" : shot==3 ? L"space.png" : cycle ? L"cycle.png" : glacier ? L"glacier.png" : L"atmosphere.png",&png,nullptr)!=Gdiplus::Ok) return 13;
    }
    // Same science overlay in the window, in CPU reference images and on WARP.
    const wchar_t* dashboards[]={L"planet-stats.png",L"solar.png",L"energy.png",L"air-stats.png",L"ice-stats.png"};
    for(int j=0;j<5;++j) {
        Gdiplus::Bitmap panel(panelWidth,panelHeight,PixelFormat32bppRGB);
        const stats::Page page{j,j==2?8:j==4?2:0,4};
        {
            Gdiplus::Graphics graphics(&panel);
            HDC dc=graphics.GetHDC();
            if(!dc) return 34;
            drawPanel(dc,evening.climate,location,0,Chart::natural,evening.seconds(),-1,-1,-1,-1,&page);
            graphics.ReleaseHDC(dc);
        }
        if(panel.Save(dashboards[j],&png,nullptr)!=Gdiplus::Ok) return 35;
    }
    // Locate the greatest layer opacity in the simulated day. No added cloud
    // mass or prescribed layer heights in the images.
    int cloudy=0,level=0;
    double peak=0.;
    for(int i=0;i<cellCount;++i) for(int j=0;j<layerCount;++j) {
        const auto depth=optics::depth(daily.climate.cells[i].layers[j]);
        if(depth>peak) { peak=depth; cloudy=i; level=j; }
    }
    if(!(peak>0.)) return 37;
    const auto cloudSite=grid()[cloudy].normal;
    for(auto chart:{Chart::clouds,Chart::balance,Chart::wind}) {
        Gdiplus::Bitmap panel(panelWidth,panelHeight,PixelFormat32bppRGB);
        {
            Gdiplus::Graphics graphics(&panel);
            HDC dc=graphics.GetHDC();
            if(!dc) return 38;
            const int layer=chart==Chart::wind?windLevel:level;
            fields.update(daily.climate,chart,daily.seconds(),true,layer);
            drawPanel(dc,daily.climate,chart==Chart::wind?windSite:cloudSite,layer,chart,daily.seconds());
            graphics.ReleaseHDC(dc);
        }
        if(panel.Save(chart==Chart::wind?L"wind-legend.png":chart==Chart::clouds?L"cloud-legend.png":L"radiation-legend.png",&png,nullptr)!=Gdiplus::Ok) return 39;
    }
    const wchar_t* instrumentsFiles[]={L"probe-cave.png",L"probe-depth.png",L"probe-cap.png",L"probe-globe.png",L"rock-heat.png",L"ice-heat.png",L"liquid.png",
                                      L"probe-cloud.png",L"probe-radiation.png",L"cloud-section.png",L"radiation-section.png",
                                      L"probe-wind.png",L"wind-section.png"};
    for(int shot=0;shot<int(std::size(instrumentsFiles));++shot) {
        const int w=1152,h=720;
        if(!reference.resize(w,h)) return 25;
        const auto& c=(shot==2 || shot==5)?winter:daily.climate;
        const double t=(shot==2 || shot==5)?calendar.seconds():daily.seconds();
        const bool wind=shot>=11;
        const int chosen=wind?windLevel:level;
        const Vec p=wind?windSite:shot>=7?cloudSite:shot==0?caverns()[0].site:(shot==2 || shot==5)?radial(357.82*deg,81.01*deg):
                    shot==4?radial(105.*deg,46.*deg):radial(85.5*deg,43.5*deg);
        selectSection(p.longitude());
        fields.update(c,wind?Chart::wind:shot>=7?(shot%2?Chart::clouds:Chart::balance):
                        shot==0 || shot>=4?Chart::temperature:shot==2?Chart::dry:Chart::buried,t,true,chosen);
        camera.x=wrap(p.latitude()*radius);
        camera.span=shot==4?1.5:shot==5?2550.:shot==0?caverns()[0].span():shot==2?185.:510.;
        camera.shift=shot==4?0.:shot==5?-.29:shot==0?-.30:-.40;
        Orbit orbit;
        orbit.enabled=shot==3 || shot==7 || shot==8 || shot==11;
        orbit.center(p,t);
        probe::Instruments tools;
        auto& ui=tools.ui;
        ui.x=w/2;
        ui.y=shot==0?int(h*(.283+.5*cavityAt(camera.x).floor/camera.span)):shot==1?307:shot==2?int(.183*h)-1:h/2;
        ui.adaptive=shot==0;
        ui.lines=shot==0;
        ui.expanded=shot<=1 || shot>=4;
        if(shot>=9 && !orbit.enabled) {
            const double centre=layerAt(c.at(p),chosen).centre;
            camera.span=fmax(100.,(wind?4.:2.5)*centre);
            camera.shift=.09;
            ui.y=int(h*(.583+camera.shift-centre/camera.span));
        }
        if(shot==4) {
            ui.adaptive=true;
            bool found=false;
            for(int x=w/2;x<w-30 && !found;x+=7) {
                for(int y=h/2-115;y<h/2+120 && !found;y+=5) {
                    ui.x=x; ui.y=y;
                    tools.prepare(w,h,c,orbit,camera,t,t);
                    found=tools.hover.part==probe::Part::rock && !tools.hover.buriedRock && tools.hover.width>.015;
                }
            }
            if(!found) return 36;
        }
        if(shot==6) { ui.extra=probe::Field::liquid; ui.y=307; }
        if(shot==5) { ui.y=h/2; ui.adaptive=true; }
        if(!shot) {
            ui.togglePin(w/2,int(ceil(h*(.283+cavityAt(camera.x).floor/camera.span))));
            tools.prepare(w,h,c,orbit,camera,t,t);
            if(tools.ui.pin.part!=probe::Part::skin) return 26;
            ui.y=int(h*(.283+.5*cavityAt(camera.x).floor/camera.span));
        }
        tools.prepare(w,h,c,orbit,camera,t,t);
        auto& ink=tools.canvas;
        if(!tools.hover.valid() || ink.hud.empty() || !std::isfinite(tools.reading)) return 27;
        if(shot>=9 && !orbit.enabled && (tools.hover.part!=probe::Part::air || tools.hover.index!=chosen)) return 40;
        if(wind && (tools.reading!=c.at(p).wind[chosen].speed() ||
            fabs(fields.sample(p).value-saturate(windScale(tools.reading)))>1.e-6)) return 45;
        if(orbit.enabled) {
            drawGlobe(reference,orbit,t);
            if(!gpu.globe(w,h,orbit,t,ScaleMode::ruler,&ink)) return 28;
        } else {
            if(ink.layer.empty()) return 29;
            const Sun sun(t);
            drawLandscape(reference,camera,nullptr,1.1,&sun);
            ink.paint(reference,ink.layer);
            const auto mode=wind?ScaleMode::grid:ScaleMode::ruler;
            drawScale(reference,camera,mode);
            if(!gpu.render(w,h,camera,mode,96,sun,1.1,&ink)) return 30;
        }
        ink.paint(reference,ink.hud);
        if(!gpu.readback(view)) return 31;
        int outside=0;
        for(int i=0;i<w*h;++i) {
            int diff=0;
            for(int bit=0;bit<24;bit+=8)
                diff=std::max(diff,abs(int((view.pixels[i]>>bit)&255)-int((reference.pixels[i]>>bit)&255)));
            outside+=diff>12;
        }
        std::printf("%ls: WARP vs CPU, %d pixels above 12 levels, reading %.7g\n",instrumentsFiles[shot],outside,tools.reading);
        if(outside>w*h/500) return 32;
        Gdiplus::Bitmap frame(w,h,w*4,PixelFormat32bppRGB,reinterpret_cast<BYTE*>(view.pixels));
        if(frame.Save(instrumentsFiles[shot],&png,nullptr)!=Gdiplus::Ok) return 33;
    }
    Gdiplus::GdiplusShutdown(token);
    return result;
}
