#pragma once
#include "../src/view/maps.hpp"
#include <cassert>
#include <cstdio>

namespace mars {
inline void checkGeology() {
    using namespace soil;
    Climate climate;
    const auto rich=radial(85.5*deg,43.5*deg);
    const auto dry=radial(105.*deg,1.*deg);
    const auto& original=climate.at(rich);
    const auto& area=original.strata;
    assert(area.ice()>20.*densityIce && climate.at(dry).strata.ice()==0.);
    assert(area.bed[0].lens==0. && area.bed[9].lens>0.);
    double volume[2]{},areaKm[2]{};
    for(int i=0;i<cellCount;++i) {
        const auto& site=grid()[i];
        const auto& c=climate.cells[i];
        assert(c.strata.valid());
        const auto d=deposit(site.normal);
        const int region=site.normal.longitude()>150.*deg;
        areaKm[region]+=site.area*d.coverage*1.e-6;
        double lens=0.;
        for(auto& bed:c.strata.bed) lens+=bed.lens/rhoIce;
        assert(fabs(lens-(1.-c.fraction)*.70*d.coverage*d.thickness)<1.e-10);
        volume[region]+=site.area*lens*1.e-9;
    }
    assert(deposit(radial(105.*deg,46.*deg)).coverage==0.);
    assert(deposit(radial(-160.5*deg,37.5*deg)).coverage>0.);
    assert(deposit(radial(199.5*deg,34.5*deg)).coverage>0.);
    assert(deposit(radial(199.5*deg,31.5*deg)).coverage==0.);
    assert(volume[0]>10000. && volume[0]<14300. && volume[1]>10000. && volume[1]<61000.);
    std::printf("Utopia/Arcadia model lens: %.2f / %.2f km3, %.2f / %.2f km2\n",
                volume[0],volume[1],areaKm[0],areaKm[1]);
    fields.update(climate,Chart::buried);
    const int position=cellIndex(rich.longitude(),rich.latitude());
    assert(fabs(fields.pixels[position].value-buriedScale(area.ice()/densityIce))<1.e-6);
    assert(buriedScale(.0001)>0. && buriedScale(0.)==0. && buriedScale(500.)==1.);
    assert(fields.sample(radial(0.,.9)).value==fields.sample(radial(tau,.9)).value);
    // A single polar cell must not become a sharp radial spoke. Smoothing
    // wraps in longitude and changes only the displayed field.
    for(int i=0;i<gridW;++i) {
        auto& polar=climate.cells[i].strata;
        for(auto& b:polar.bed) b.pore=b.lens=0.;
    }
    climate.cells[0].strata.bed[0].pore=.1;
    fields.update(climate,Chart::buried);
    double sum=0.;
    for(int i=0;i<gridW;++i) sum+=fields.pixels[i].value;
    assert(fabs(sum-buriedScale(.1/densityIce))<1.e-7);
    assert(fields.pixels[1].value>0. && fields.pixels[1].value==fields.pixels[gridW-1].value);
    assert(climate.cells[0].strata.ice()==.1 && climate.cells[1].strata.ice()==0.);
    auto energy=[](const Column& c,bool potential) {
        double e=c.layers[0].heat()+latentH2O*c.layers[0].gas[Vapour];
        for(int j=0;j<beds;++j) {
            const Bed& b=c.strata.bed[j];
            e+=b.capacity()*c.meanBed(j)+latentH2O*b.vapour;
            if(potential) e-=gravity*b.mass()*(face(first[j])+.5*width(j));
        }
        return e;
    };
    auto water=[](const Column& c) { return c.layers[0].gas[Vapour]+c.strata.water(); };
    auto mix=original;
    mix.strata.drive=(1u<<(beds-1))-1u;
    assert(drive(mix,0.,3600.)==0. && mix.strata.work==0.);
    const double input=drive(mix,400.,3600.)*3600.;
    assert(input>0. && fabs(mix.strata.work-input)<1.e-7);
    assert(fabs(energy(mix,true)-energy(original,true)-input)<.002);
    assert(fabs(water(mix)-water(original))<1.e-9);
    for(int k=0;k<grains;++k) {
        double change=0.;
        for(int j=0;j<beds;++j) {
            const auto& b=mix.strata.bed[j];
            assert(b.kg!=area.bed[j].kg && b.valid(width(j)));
            change+=b.kg[k]-area.bed[j].kg[k];
        }
        assert(fabs(change)<1.e-9);
    }
    assert(mix.medium(207.).heat!=original.medium(207.).heat);
    assert(mix.medium(207.).k!=original.medium(207.).k);
    mix.strata.drive=0;
    assert(drive(mix,400.,3600.)==0. && mix.strata.bed[0].kg!=area.bed[0].kg);
    // Warm pore ice, cold trap directly below it. Use both background
    // gases at the same pressure, then repeat with a dense atmosphere.
    auto trial=[&](Gas gas,double pressure,double warm) {
        auto c=climate.at(dry);
        c.gas={}; c.gas[gas]=pressure/gravity;
        c.air=c.nearAir=210.; c.stratify();
        c.subsurface.t.fill(166.);
        for(int i=first[0];i<first[1];++i) c.node(i)=warm;
        c.strata.bed[0].pore=.05;
        const double before=energy(c,false),mass=water(c);
        diffuse(c,pressure,3600.);
        assert(c.strata.valid() && c.strata.bed[0].pore<.05 && c.strata.bed[1].pore>0.);
        assert(c.ground<warm && c.meanBed(1)>166. && c.layers[0].gas[Vapour]>0.);
        assert(fabs(energy(c,false)-before)<.002 && fabs(water(c)-mass)<1.e-13);
        return .05-c.strata.bed[0].pore;
    };
    const auto cold=trial(CO2,610.,200.),warm=trial(CO2,610.,240.);
    assert(warm>cold && warm>trial(N2,100000.,240.));
    assert(fabs(trial(N2,610.,240.)-warm)<.001);
    auto exhausted=climate.at(dry);
    exhausted.strata.bed[0].lens=1.e-12;
    exhausted.ground=260.; exhausted.subsurface.t.fill(260.);
    exhausted.layers[0].gas[Vapour]=0.;
    diffuse(exhausted,610.,3600.);
    assert(exhausted.strata.ice()==0. && fabs(water(exhausted)-1.e-12)<1.e-19);
    double hot=330.,cool=180.;
    Reservoir source{hot,9000.},sink{cool,5000.};
    const double q=sink.exchange(source,4.,1.e6);
    assert(q>0. && cool<hot && fabs(9000.*(330.-hot)-5000.*(cool-180.))<1.e-8);
    assert(sink.exchange(source,0.,3600.)==0.);
    // A finite artificial body with the very same contacts as a stone.
    const thermal::Body body{{7800.,480.,36.,.2,.9},{.005,.02,.08,.01,.25}};
    thermal::State battery{290.,290.};
    const double initialHeat=body.energy(battery)+cool*sink.capacity+hot*source.capacity;
    const double emitted=body.advance(battery,1.,sink,source,200.,1.25,50.,0.,3600.);
    const double stop=body.energy(battery)+cool*sink.capacity+hot*source.capacity;
    assert(fabs(stop-initialHeat-3600.*(40.*body.shape.footprint-emitted))<1.e-6);
    std::printf("12 beds, Utopia %.3f m ice equivalent. Evaporation at 200/240 K: %.6g / %.6g kg/m2. Mass and heat passed.\n",
                area.ice()/densityIce,cold,warm);
}
} // namespace mars
