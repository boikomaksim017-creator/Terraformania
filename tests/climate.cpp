#include "../src/save.hpp"
#include "../src/maps.hpp"
#include <cassert>
#include <cstdio>
#include <chrono>
#include <string>

using namespace mars;
static double drift(double a,double b) { return fabs(a-b)/fmax(1.,fabs(b)); }
static void compare(const Budget& b,const Budget& initial) {
    assert(drift(b.water(),initial.water())<1.e-10);
    assert(drift(b.carbon(),initial.carbon())<1.e-10);
    for(int j=0;j<gasCount;++j) if(j!=Vapour && j!=CO2)
        assert(drift(b.gas[j],initial.gas[j])<1.e-10);
}
static void checkLayer(const Column& c) {
    Inventory recovered{};
    double previous=1.e6;
    for(int i=0;i<layerCount;++i) {
        auto layer=layerAt(c,i);
        assert(layer.pressure<previous && layer.density>0 && layer.energy>0 && layer.volume>0);
        previous=layer.pressure;
        double sum=0;
        for(int j=0;j<gasCount;++j) {
            recovered[j]+=layer.amount[j];
            sum+=layer.partial[j];
        }
        assert(drift(sum,layer.pressure)<1.e-11);
        assert(layer.relative>=0 && layer.relative<100.1);
        assert(layer.absolute>=0 && layer.condensation<=layer.temperature+.01);
    }
    for(int j=0;j<gasCount;++j) assert(drift(recovered[j],c.gas[j])<1.e-12);
}
static void checkExchange() {
    Climate air;
    auto c=air.cells[cellCount/2];
    c.ice=0; c.dry=0;
    c.ground=134;
    const auto initial=c;
    Climate::exchange(c,0.,300.);
    assert(c.dry>0 && c.gas[CO2]<initial.gas[CO2]);
    assert(c.gas[N2]==initial.gas[N2]);
    assert(Mixture(c.gas).fraction(c.gas[N2],N2)>Mixture(initial.gas).fraction(initial.gas[N2],N2));
    assert(drift(c.gas[CO2]+c.dry,initial.gas[CO2])<1.e-12);
    const double winter=c.dry;
    c.ground=210.;
    Climate::exchange(c,450.,600.);
    assert(c.dry<winter);
    c.ice=1.;
    c.dry=0.;
    c.ground=243.;
    c.air=230.;
    double wet=c.gas[Vapour];
    Climate::exchange(c,230.,300.);
    assert(c.ice<1. && c.gas[Vapour]>wet);
    c.ground=162.;
    const auto ice=c.ice;
    Climate::exchange(c,0.,300.);
    assert(c.ice>ice);
    Inventory change{};
    change[CO2]=1.;
    assert(!c.react(change));
    change[CO2]=-1.; change[CO]=1.; change[O2]=.5;
    assert(c.react(change) && c.gas[O2]>initial.gas[O2]);
    assert(fabs(saturationPa(273.15)-611.15)<.1);
    assert(fabs(frostPoint(saturationPa(195.))-195.)<.001);
    assert(fabs(dryPoint(610.)-148.)<.01);
}
int main() {
    assert(atlas.load());
    checkExchange();
    World w;
    double area=0;
    for(auto& site:grid()) area+=site.area;
    assert(drift(area,planetArea)<1.e-12);
    const auto initial=w.climate.budget();
    // Thin frost must be distinguishable from bare soil in both maps.
    auto sample=w.climate;
    const int equator=cellCount/2;
    sample.cells[equator].ice=0; sample.cells[equator].dry=0;
    sample.cells[equator+1].ice=densityIce*.001; sample.cells[equator+1].dry=densityCO2*.006;
    sample.cells[equator+2].ice=densityIce*1000.; sample.cells[equator+2].dry=densityCO2*3.;
    for(int i=0;i<gridW;++i) {
        sample.cells[i].ice=(i==0 ? densityIce*1000. : 0.);
        sample.cells[i].dry=(i==0 ? densityCO2*3. : 0.);
    }
    for(auto mode:{Chart::dry,Chart::water}) {
        fields.update(sample,mode);
        assert(fields.pixels[equator].value==0 && fields.pixels[equator+2].value==1);
        assert(fields.pixels[equator+1].value>.23 && fields.pixels[equator+1].value<.26);
        // The polar filter crosses longitude zero without changing mass or section depth.
        double sum=0;
        for(int i=0;i<gridW;++i) sum+=fields.pixels[i].value;
        assert(fabs(sum-1.)<1.e-6 && fields.pixels[1].value==fields.pixels[gridW-1].value);
        assert(fields.depth[0].water==1000 && fields.depth[0].dry==3 && fields.depth[1].water==0);
    }
    checkLayer(w.climate.cells[cellCount/2]);
    double lowest=initial.meanPressure(),highest=lowest,maxRH=0;
    World continuous;
    for(int season=0;season<4;++season) {
        w.nextSeason();
        const auto balance=w.climate.budget();
        compare(balance,initial);
        // Replay at the fastest continuous speed (one hour per update) up
        // to the very same tick. A warm bias can erase the winter cap even
        // if conservation alone still passes.
        continuous.integrate(w.ticks-continuous.ticks);
        const auto hourly=continuous.climate.budget();
        compare(hourly,initial);
        assert(fabs(balance.meanPressure()-hourly.meanPressure())<12.);
        if(season==0 || season==2) {
            const int cold=season==0?1:0;
            assert(hourly.cap[cold]>hourly.cap[1-cold]);
            assert(drift(balance.cap[cold],hourly.cap[cold])<.12);
        }
        std::printf("Hourly pressure %.2f Pa, dry caps N %.4g / S %.4g kg\n",
                    hourly.meanPressure(),hourly.cap[0],hourly.cap[1]);
        lowest=fmin(lowest,balance.meanPressure());
        highest=fmax(highest,balance.meanPressure());
        for(const auto& c:w.climate.cells) {
            assert(c.valid());
            maxRH=fmax(maxRH,humidity(c,Mixture(c.gas)));
        }
        for(int k=0;k<cellCount;k+=257) checkLayer(w.climate.cells[k]);
        if(season==0) assert(balance.cap[1]>balance.cap[0]);
        if(season==2) assert(balance.cap[0]>balance.cap[1]);
        std::printf("Ls %.2f pressure %.2f Pa, dry caps N %.4g / S %.4g kg, H2O drift %.3g CO2 drift %.3g\n",
            Sun(w.seconds()).ls/deg,balance.meanPressure(),balance.cap[0],balance.cap[1],
            drift(balance.water(),initial.water()),drift(balance.carbon(),initial.carbon()));
    }
    assert(highest-lowest>15 && lowest>350 && highest<820 && maxRH<=1.001);
    // Camera motion and section changes must not reinitialize global physics.
    const auto frozen=w.climate.cells;
    w.changeTrack(1.7); w.changeTrack(-1.);
    for(int i=0;i<cellCount;++i) {
        const auto& c=w.climate.cells[i];
        assert(c.gas==frozen[i].gas && c.ice==frozen[i].ice && c.ground==frozen[i].ground);
    }
    const auto path=std::filesystem::temp_directory_path()/("mars7-"+
        std::to_string(std::chrono::steady_clock::now().time_since_epoch().count())+".mars");
    Save src,dst;
    src.world=w;
    assert(storage::write(path,src) && storage::read(path,dst));
    assert(std::filesystem::remove(path));
    src.world.integrate(610); dst.world.integrate(610);
    for(int i=0;i<cellCount;++i) {
        const auto& a=src.world.climate.cells[i];
        const auto& b=dst.world.climate.cells[i];
        assert(a.gas==b.gas && a.air==b.air && a.ground==b.ground && a.dry==b.dry &&
               a.ice==b.ice && a.bound==b.bound && a.haze==b.haze && a.dust==b.dust);
    }
    compare(dst.world.climate.budget(),initial);
    std::puts("Conservation, all layers, frost, gas fractions, humidity and full climate restore passed.");
}
