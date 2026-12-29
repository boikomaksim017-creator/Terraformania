#include "../src/save.hpp"
#include "../src/maps.hpp"
#include <cassert>
#include <algorithm>
#include <cstdio>
#include <chrono>
#include <string>

using namespace mars;
static double drift(double a,double b) { return fabs(a-b)/fmax(1.,fabs(b)); }
static void compare(const Budget& b,const Budget& initial) {
    assert(drift(b.water(),initial.water())<1.e-10);
    assert(drift(b.carbon(),initial.carbon())<1.e-10);
    for(int j=0;j<gasCount;++j) if(j!=Vapour && j!=CO2) {
        const double lost=j==O2 ? b.escaped-initial.escaped : 0.;
        assert(drift(b.gas[j]+lost,initial.gas[j])<1.e-10);
    }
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
static void checkGlaciers() {
    Climate air;
    fields.update(air,Chart::water);
    auto h=[](double lon,double lat) { return fields.section(radial(lon*deg,lat*deg)).water; };
    assert(h(357.82,81.01)>1300 && h(357.82,81.01)<1600);
    assert(fabs(h(357.82,80.999999)-h(357.82,81.000001))<.01);
    assert(fabs(h(-.000001,81.)-h(.000001,81.))<.01);
    assert(h(0.,90.)==h(211.,90.) && h(0.,-90.)==h(133.,-90.));
    assert(h(1.,-85.90)>3400 && h(0.,-90.)>1500 && h(0.,65.)<.01);
    for(double metres:{0.,.001,.05,1.,10.,15.,2000.,4000.})
        assert(fabs(iceMetres(iceScale(metres))-metres)<1.e-9);
    const auto initial=air.budget();
    const double north=initial.waterCap[0]/densityIce/1.e9,south=initial.waterCap[1]/densityIce/1.e9;
    std::printf("SHARAD %.0f km3, MARSIS %.0f km3; %.1f m at 81.01 N, 357.82 E\n",
                north,south,h(357.82,81.01));
    // Grade against the published totals and lock the digitised grid.
    assert(fabs(north-821000.)<.08*821000. && fabs(south-1600000.)<200000.);
    assert(fabs(north-777883.)<5. && fabs(south-1793222.)<5.);
    // The thin ochre outline in panel e is not a second kilometre-high rim.
    for(int row=45;row<=48;++row) assert(atlas.polar[row*iceW]<180);
    assert(air.sheet.motion(radial(deg,-85.90*deg),air.cells).mmPerYear>0.);
    assert(Glacier::mobility(1000.,200.)>Glacier::mobility(1000.,165.));
    assert(Glacier::mobility(0.,190.)==0.);
    auto& c=air.cells[0];
    c.ice=c.dry=0.;
    c.ground=249.; c.air=235.;
    const auto wet=c.sheetMass()+c.gas[Vapour]+c.bound+c.haze;
    Climate::exchange(c,350.,300.);
    assert(c.loss>0 && c.sheetMass()<c.bulk);
    assert(fabs(c.sheetMass()+c.ice+c.gas[Vapour]+c.bound+c.haze-wet)<1.e-8);
    auto after=air.budget();
    air.sheet.advance(air.cells,solSeconds);
    compare(air.budget(),after);
    assert(c.loss==0.);
    // Isolate a thick donor across longitude zero. Actual flow, independent
    // of sublimation, must reach lower neighbours on both sides of the seam.
    for(auto& d:air.cells) { d.ice=d.dry=0.; d.core=211.; }
    for(double& z:air.sheet.h) z=0.;
    const int peak=iceW*24;
    air.sheet.h[peak]=3700.;
    air.sheet.collect(air.cells);
    after=air.budget();
    air.sheet.advance(air.cells,solSeconds);
    assert(air.sheet.h[peak]<3700. && air.sheet.h[westOf(peak)]>0. && air.sheet.h[peak+1]>0.);
    assert(air.sheet.h[peak+iceW]>0. && air.sheet.h[peak-iceW]>0.);
    for(double z:air.sheet.h) assert(z>=0.);
    compare(air.budget(),after);
}
static void checkSol() {
    const double lon=267.13*deg;
    const Vec site=radial(lon,1.60*deg);
    double time=seasonTime(33.1*deg);
    time+=(10.+37./60.-Sun(time).hour(lon))*solSeconds/24.;
    World scene;
    scene.integrate(uint64_t(round(time/6.)),true);
    for(uint64_t stride:{60u,600u}) {
        World w=scene;
        double low[3]={500,500,500},high[3]{};
        bool crossed=false;
        for(uint64_t ticks=0;ticks*6.<solSeconds;ticks+=stride) {
            const auto& c=w.climate.at(site);
            double sample[]={c.ground,layerAt(c,0).temperature,layerAt(c,1).temperature};
            if(!ticks) {
                std::printf("1.60 N 267.13 E, Ls %.2f, hour %.2f: ground %.2f C, low air %.2f C, 10 m %.2f C\n",
                    Sun(w.seconds()).ls/deg,Sun(w.seconds()).hour(lon),sample[0]-273.15,sample[1]-273.15,sample[2]-273.15);
            }
            for(int j=0;j<3;++j) {
                low[j]=fmin(low[j],sample[j]); high[j]=fmax(high[j],sample[j]);
            }
            assert(c.minGround<=c.ground && c.maxGround>=c.ground);
            assert(c.minAir<=sample[1] && c.maxAir>=sample[1]);
            const double last=Sun(w.seconds()).hour(268.5*deg);
            w.integrate(stride);
            if(Sun(w.seconds()).hour(268.5*deg)<last) {
                crossed=true;
                assert(c.minGround==c.maxGround && c.minAir==c.maxAir);
            }
        }
        const double ground=high[0]-low[0],nearGround=high[1]-low[1],upper=high[2]-low[2];
        std::printf("Step %.0f s, daily ranges %.2f / %.2f / %.2f K\n",stride*6.,ground,nearGround,upper);
        assert(crossed && ground>70. && ground<120. && nearGround>45. && upper>35.);
        assert(ground>nearGround && nearGround>upper);
    }
}
int main() {
    assert(atlas.load());
    checkSol();
    checkExchange();
    checkGlaciers();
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
    sample.cells[equator+2].ice=densityIce*4000.; sample.cells[equator+2].dry=densityCO2*3.;
    for(int i=0;i<gridW;++i) {
        sample.cells[i].ice=(i==0 ? densityIce*4000. : 0.);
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
        assert(fields.depth[0].water==4000 && fields.depth[0].dry==3 && fields.depth[1].water==0);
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
        assert(balance.escaped>0 && drift(hourly.escaped,balance.escaped)<.01);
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
    src.world.integrate(15000); dst.world.integrate(15000);
    assert(src.world.climate.sheet.h==dst.world.climate.sheet.h);
    assert(!std::equal(w.climate.sheet.h.begin(),w.climate.sheet.h.end(),atlas.polar.begin()));
    Save bad=dst;
    bad.world.climate.sheet.h[4]=-1.;
    assert(!storage::write(path,bad));
    for(int i=0;i<cellCount;++i) {
        const auto& a=src.world.climate.cells[i];
        const auto& b=dst.world.climate.cells[i];
        assert(a.gas==b.gas && a.air==b.air && a.ground==b.ground && a.dry==b.dry &&
               a.ice==b.ice && a.bound==b.bound && a.haze==b.haze && a.dust==b.dust &&
               a.core==b.core && a.bulk==b.bulk && a.loss==b.loss && a.nearAir==b.nearAir &&
               a.substrate==b.substrate && a.minGround==b.minGround && a.maxGround==b.maxGround &&
               a.minAir==b.minAir && a.maxAir==b.maxAir);
    }
    compare(dst.world.climate.budget(),initial);
    std::puts("Conservation, all layers, frost, gas fractions, humidity and full climate restore passed.");
}
