#pragma once
#include "../src/sim/core/world.hpp"
#include "../src/view/instruments.hpp"
#include <cassert>

inline void checkInstruments(const mars::World& world) {
    using namespace mars;
    using probe::Field;
    using probe::Part;
    const auto& state=world.climate;
    const auto before=state.budget();
    const auto& hall=caverns()[0];
    selectSection(hall.site.longitude());
    fields.update(state,Chart::temperature);
    Camera camera;
    camera.x=wrap(hall.site.latitude()*radius);
    camera.span=hall.span();
    camera.shift=-.30;
    Orbit orbit;
    probe::Instruments device;
    auto& ui=device.ui;
    constexpr int w=800,h=520;
    auto frame=[&]() { device.prepare(w,h,state,orbit,camera,world.seconds(),world.seconds()); };
    ui.x=w/2; ui.y=int(h*(.283+.5*cavityAt(camera.x).floor/camera.span));
    ui.request=true;
    frame();
    const auto& air=state.caves[0].zone[1];
    assert(device.hover.part==Part::gas && ui.pin.caveId==0 && ui.pin.room==1);
    assert(device.reading==air.air.t-273.15);
    assert(!device.canvas.layer.empty() && !device.canvas.hud.empty());
    const auto location=ui.pin;
    const auto cut=probe::Slice(device.section.mesh,device.section.view,camera,ui.x,false);
    ui.y=int(ceil(cut.screen(cut.cut.floor)));
    frame();
    assert(device.section.builds==1);
    assert(device.hover.part==Part::skin && device.hover.index==cave::Floor);
    assert(device.reading==air.skin[cave::Floor].t-273.15);
    {
        const probe::Context context(state,world.seconds(),Field::temp);
        const probe::Profile profile(state,device.hover.p);
        const probe::Sample skin(context,profile,device.hover,{});
        probe::Card details;
        details.describe(skin,true,false);
        const auto& rows=details.rows;
        assert(rows.at(rows.size()-2).value==probe::number(air.skin[cave::Floor].middle-273.15)+L" °C");
        assert(rows.back().value==probe::number(air.skin[cave::Floor].inner-273.15)+L" °C");
    }
    ui.adaptive=true; ui.lines=true; ui.arrows=true;
    ui.leave(); camera.zoom(.55,0,w,h);
    frame();
    assert(ui.pin.depth==location.depth && ui.pin.p.x==location.p.x && device.scale.adaptive);
    const probe::Context env(state,world.seconds(),Field::temp);
    const probe::Profile pr(state,ui.pin.p);
    const probe::Sample pinned(env,pr,ui.pin,{});
    assert(pinned.value(Field::temp)==air.air.t-273.15);
    assert(pinned.value(Field::pressure)==air.pressure(cave::plans()[0].room[1]));
    assert(std::isnan(pinned.value(Field::buried)));
    assert(std::isnan(pinned.value(Field::dry)));
    assert(pr.temp(.1)==pr.c.node(soil::tenCm));
    assert(std::isnan(pr.temp(501.)));
    assert(pr.layer(pr.air[0].top+.01)==1);
    for(auto f:{Field::water,Field::dry,Field::buried,Field::temp,Field::flow,Field::clouds,Field::balance}) {
        probe::Scale scale(f);
        for(double t:{0.,.1,.4,.5,.75,.99}) assert(fabs(scale.position(scale.label(t))-t)<1.e-6);
    }
    probe::Scale scale(Field::temp);
    scale.fit(-64.,-64.);
    assert(scale.hi>scale.lo && fabs(scale.position(-64.)-.5)<1.e-12);
    assert(scale.position(300.)>1.);
    {
        probe::Scale signedFlux(Field::balance);
        assert(signedFlux.position(0.)==.5 && signedFlux.label(.5)==0.);
        signedFlux.fit(-1.,15.);
        assert(signedFlux.position(0.)==.5 && signedFlux.label(.5)==0.);
        assert(signedFlux.position(-25.)<0. && signedFlux.position(25.)>1.);
        Climate sky=state;
        const double seconds=.12*solSeconds;
        sky.illumination=2.;
        const Sun sun(seconds);
        const int i=cellIndex(sun.dir.longitude(),sun.dir.latitude());
        const auto p=grid()[i].normal;
        auto& cell=sky.cells[i];
        cell.layers[3].cloud=.00031;
        cell.layers[3].drops=.00013;
        cell.layers[4].cloud=.00025;
        cell.collectAir();
        const auto before=sky.budget();
        const probe::Profile profile(sky,p);
        const probe::Context context(sky,seconds,Field::balance);
        const auto mu=p.dot(sun.dir);
        const auto expected=optics::diagnose(cell,sky.illumination*sun.flux*mu*Sky(sun).transmission(p),mu);
        const auto globe=probe::Location::surface(p);
        const probe::Sample top(context,profile,globe,{});
        assert(top.value(Field::balance)==expected.net);
        assert(fabs(top.value(Field::clouds)-expected.cloud)<1.e-12);
        assert(top.value(Field::solar)==expected.absorbed);
        const probe::Sample surface(context,profile,{p,Part::surface},{});
        assert(surface.value(Field::balance)==expected.surface);
        double depth=0.,gain=surface.value(Field::balance);
        for(int j=0;j<layerCount;++j) {
            const probe::Sample air(context,profile,{p,Part::air,-profile.air[j].centre,j},{});
            assert(air.value(Field::balance)==expected.layer[j]);
            assert(air.value(Field::clouds)==expected.depth[j]);
            gain+=air.value(Field::balance);
            depth+=air.value(Field::clouds);
        }
        assert(fabs(depth-expected.cloud)<1.e-12 && fabs(gain-expected.net)<1.e-8);
        fields.update(sky,Chart::balance,seconds,false);
        assert(!fields.globeReady && surface.value(Field::balance)==expected.surface);
        for(auto chart:{Chart::balance,Chart::clouds}) {
            fields.update(sky,chart,seconds);
            assert(fields.globeReady);
            const auto field=probe::fromMap(chart);
            const auto encoded=probe::Scale(field).position(top.value(field));
            assert(fabs(fields.sample(p).value-saturate(encoded))<1.e-6);
        }
        const auto after=sky.budget();
        assert(before.water()==after.water() && before.carbon()==after.carbon());
        fields.update(state,Chart::temperature);
    }
    orbit.enabled=true;
    orbit.center(hall.site,0.);
    ui.x=0; ui.y=0; frame();
    assert(!device.hover.valid());
    ui.x=w/2; ui.y=h/2;
    frame();
    assert(device.hover.globe && device.hover.part==Part::surface);
    assert(device.hover.p.dot(hall.site)>.999);
    ui.togglePin(ui.x,ui.y);
    assert(!ui.pin.valid());
    orbit.enabled=false;
    selectSection(-1.);
    fields.update(state,Chart::buried);
    camera=Camera{}; camera.span=120.; camera.shift=-.25;
    ui.y=330; ui.expanded=true;
    frame();
    assert(device.hover.part==Part::soil && device.reading>=0.);
    const auto p=device.hover.p;
    const auto& col=state.at(p);
    assert(device.reading==col.strata.bed[soil::layer(device.hover.depth)].ice()/densityIce);
    for(int f=int(Field::height);f<int(Field::end);++f) {
        ui.cycle(1); frame();
        assert(int(ui.extra)==f && !device.canvas.layer.empty());
        if(ui.extra==Field::liquid)
            assert(device.reading==col.strata.bed[soil::layer(device.hover.depth)].liquid);
    }
    ui.cycle(1);
    assert(ui.extra==Field::height);
    ui.cycle(-1);
    assert(ui.extra==Field::infrared);
    const auto after=state.budget();
    assert(before.carbon()==after.carbon() && before.water()==after.water());
    assert(state.caves[0].zone[1].air.t==pinned.temperature());
    fields.update(state,Chart::natural);
}
