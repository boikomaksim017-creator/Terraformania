#include "../src/platform/resources.hpp"
#include "../src/render/ground.hpp"
#include <algorithm>
#include <cassert>
#include <cstdio>

using namespace mars;

void checkIceMargin() {
    // The reported site straddles the boundary of the 66–69 and 69–72 N rows.
    const double lon=168.18*deg,lat=69*deg;
    for(int i=0;i<cellCount;++i)
        fields.depth[i]=i/gridW<7 ? Deposit{.01f,.045f} : Deposit{};
    const auto middle=fields.section(radial(lon,lat));
    assert(fabs(middle.water-.005)<1.e-6 && fabs(middle.dry-.0225)<1.e-6);
    assert(fields.section(radial(lon,lat-1.1/radius)).dry==0);
    assert(fields.section(radial(lon,lat+1.1/radius)).dry==.045f);
    assert(fields.depth[cellIndex(lon,lat+1./radius)].water==.01f);
    fields.depth[cellIndex(tau-.01,deg)]={.08f,0.f};
    assert(fabs(fields.section(radial(0.,deg)).water-.04)<1.e-6);

    // At 500 px/m the mineral bed lies 30 pixels below a 6 cm deposit.
    // A tall rock protrudes, a pebble stays embedded and a buried fragment
    // remains visible below the layer. None may vanish at the old 5 cm cutoff.
    Surface s;
    assert(s.resize(200,500));
    Camera c;
    c.span=1.;
    Ground terrain(s,c);
    for(int x=0;x<s.w;++x) s.edge[x]={200.,501.};
    constexpr Pixel background=0xabcdef;
    auto render=[&](Deposit d) {
        std::fill_n(s.pixels,s.w*s.h,background);
        std::fill(fields.depth.begin(),fields.depth.end(),d);
        std::vector<Light> columns;
        lighting(s,c,Sun(),columns);
        auto stone=[&](double x,double y,double size) {
            terrain.raster({x,y,size,.5*size,0,.5,.75,.7,1,.1,.5,.3},columns.data());
        };
        stone(75.5,200.,140.);
        stone(170.5,200.,40.);
        stone(75.5,285.,40.);
        return std::vector<Pixel>(s.pixels,s.pixels+s.w*s.h);
    };
    const auto bare=render({});
    for(Deposit d:{Deposit{.06f,0},Deposit{0,.06f},Deposit{.02f,.04f}}) {
        const auto covered=render(d);
        assert(covered[160*s.w+75]==background);
        assert(covered[183*s.w+75]==bare[153*s.w+75]);
        assert(covered[183*s.w+75]!=background);
        assert(covered[215*s.w+75]==bare[185*s.w+75]);
        assert(covered[195*s.w+170]==background);
        assert(covered[225*s.w+170]!=background);
        assert(covered[315*s.w+75]!=background);
    }
    const auto deep=render({700.f,1.f});
    for(Pixel p:deep) assert(p==background);
    assert(render({})==bare);
}

void checkShadows() {
    Surface s;
    assert(s.resize(300,220));
    for(int x=0;x<s.w;++x) s.edge[x]={120.,221.};
    const Stone basalt{150.,120.,64.,32.,0.,.5,.75,.7,1.,.1,.5,.3};
    auto shade=[&](double along,double up,float ice) {
        std::vector<Light> lights(s.w);
        for(auto& l:lights) { l.surface=l.rock=1.f; l.ambient=.25f; l.water=ice; }
        castStones(s,{basalt},lights,along,up);
        for(auto& l:lights) assert(l.surface>=l.ambient && l.rock==1.);
        return lights;
    };
    const auto left=shade(1.,.25,0.f),right=shade(-1.,.25,0.f);
    assert(left[80].surface<.4f && left[220].surface==1.);
    assert(right[80].surface==1. && right[220].surface<.4f);
    assert(shade(1.,1.,0.f)[80].surface==1.);
    assert(shade(1.,.25,32.f)[80].surface==1.);
    assert(shade(1.,.25,4.f)[80].surface<.4f);
    assert(shade(1.,-.1,0.f)[80].surface==1.);
    assert(shade(0.,1.,0.f)[80].surface==1.);
    std::fill_n(s.pixels,s.w*s.h,0);
    Camera camera;
    Ground(s,camera).raster(basalt,left.data());
    // Interior pixels on both sides and below the rim have one colour.
    const Pixel base=s.pixels[110*s.w+150];
    assert(base);
    for(int y=110;y<124;++y) for(int x=140;x<161;++x)
        assert(s.pixels[y*s.w+x]==base);
}

void checkGeology() {
    const Outcrop lake=Outcrop::at(radial(77.6*deg,18.4*deg));
    const Outcrop lava=Outcrop::at(radial(244.*deg,9.*deg));
    assert(lava.volcanic>.95 && lake.sedimentary>.95);
    auto frequency=[](Outcrop o,RockType t) {
        int n=0;
        for(int i=0;i<1000;++i) n+=o.type(i*.001)==t;
        return n;
    };
    assert(frequency(lake,RockType::layered)>frequency(lava,RockType::layered));
    assert(frequency(lava,RockType::basalt)>frequency(lake,RockType::basalt));
    activeSection.craters={{0.,0.,12.}};
    auto rim=lava,bowl=lava;
    Geology::ejecta(rim,length-6.);
    Geology::ejecta(bowl,0.);
    assert(rim.exposure>lava.exposure && bowl.exposure==0.);
    assert(frequency(rim,RockType::breccia)>frequency(lava,RockType::breccia));
    activeSection.craters.clear();
    assert(caverns().size()==caveCount);
    int tharsis=0;
    for(int id=0;id<caveCount;++id) {
        const auto& c=caverns()[id];
        const double lon=c.site.longitude()/deg;
        tharsis+=lon>210. && lon<270.;
        assert(c.mouth>=12.5 && c.mouth<=125. && c.depth>c.mouth);
        const auto entrance=c.section(id,0.,0.);
        const auto vault=c.section(id,1.3*c.mouth,0.);
        assert(entrance.open() && entrance.contains(.5*entrance.floor));
        assert(!entrance.contains(entrance.floor) && vault.roof>0. && vault.floor>vault.roof);
        assert(c.section(id,2.*c.major,0.).id<0);
    }
    assert(tharsis>caveCount/2);
    const auto& c=caverns()[0];
    selectSection(c.site.longitude());
    Camera camera;
    camera.x=wrap(c.site.latitude()*radius);
    camera.span=1.;
    Surface view;
    assert(view.resize(1080,620));
    const auto v=cavityAt(camera.x);
    assert(v.open() && v.id==0 && fabs(camera.focusDepth()-v.floor)<1.e-7);
    int stones=0;
    Ground(view,camera).stones(nullptr,1.1,[&](const Stone& rock) {
        assert(rock.inside);
        ++stones;
    });
    assert(stones>0);
    const auto day=caveLight(v,0.,1.,Sun(),1.,1.);
    const auto night=caveLight(v,0.,1.,Sun(.5*solSeconds),1.,0.);
    assert(day.floorLight>night.floorLight);
    selectSection(positive(c.site.longitude()+tau*.5));
    assert(fabs(cavityAt(wrap(length*.5-camera.x)).floor-v.floor)<1.e-6);
    selectSection(-1.);
    std::printf("%d model caves, %d in Tharsis longitudes, %d floor fragments.\n",caveCount,tharsis,stones);
}

int main() {
    assert(loadPlanet());
    checkShadows();
    checkIceMargin();
    Surface a,b;
    constexpr int w=960,h=540;
    const bool ready=a.resize(w,h) && b.resize(w,h);
    if(!ready) return 1;
    Camera c;
    c.span=1;
    drawLandscape(a,c);
    b.draw(c);
    int above=0, below=0;
    for(int i=0;i<w;++i) {
        for(int j=0;j<h;++j) {
            if(a.pixels[j*w+i]==b.pixels[j*w+i]) continue;
            if(j+1<b.edge[i].top) ++above;
            if(j>b.edge[i].top) ++below;
        }
    }
    assert(above>100 && below>100);

    // Neither the sequence of visited positions nor the zoom history is a seed.
    Camera saved=c;
    c.pan(w,30,h);
    c.zoom(1e7,.3,w,h);
    drawLandscape(b,c);
    c=saved;
    drawLandscape(b,c);
    assert(!memcmp(a.pixels,b.pixels,w*h*sizeof(Pixel)));

    // Changing the width reveals more of the same view at constant scale.
    if(!b.resize(w+400,h)) return 1;
    drawLandscape(b,c);
    for(int j=0;j<h;++j) {
        // The rim uses a slope probe a few pixels either side of the column.
        assert(!memcmp(a.pixels+j*w+10,b.pixels+j*b.w+210,(w-20)*sizeof(Pixel)));
    }

    // A close-up centred on the seam must show the same stones on both laps.
    if(!b.resize(w,h)) return 1;
    c.x=0;
    drawLandscape(a,c);
    c.x=length;
    drawLandscape(b,c);
    int different=0;
    for(int i=0;i<w*h;++i) different+=a.pixels[i]!=b.pixels[i];
    assert(different<20); // subpixel rounding at offsets of 21,338 km
    c.pan(-w,0,h);
    assert(c.x>0 && c.x<2);

    // A rock under the cursor should remain there during a series of zooms.
    c.x=start;
    c.span=8;
    const double focus=.65;
    const double point=c.x+focus*c.span*c.localFactor();
    for(int i=0;i<12;++i) c.zoom(1./Camera::wheelStep,focus,w,h);
    assert(c.span==1.);
    assert(fabs((point-c.x)/c.localFactor()/c.span-focus)*h<.01);
    checkGeology();
    printf("Close-up, resize, cursor and seam checks passed (%d rounded pixels).\n",different);
}
