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
static void checkSpectrum() {
    Column c;
    c.ground=260.;
    c.air=c.nearAir=200.;
    auto flux=[&](Gas gas,double pressure,Gas add=N2,double amount=0.) {
        c.gas={};
        c.gas[gas]=pressure/gravity-amount;
        c.gas[add]+=amount;
        Mixture mix(c.gas);
        assert(fabs(mix.pressure()-pressure)<1.e-7);
        auto r=ir::transfer(c,mix);
        const double surface=ir::emissivity*ir::flux(c.ground);
        assert(r.absorbed>=0 && r.absorbed<=surface && r.down>=0 && r.space>0);
        // Net ground + air + escaping flux (W/m²), including IR reflection.
        assert(fabs((r.toGround()-surface)+(r.absorbed-r.airLoss())+r.space)<1.e-9);
        return r;
    };
    const auto carbon=flux(CO2,610.),nitrogen=flux(N2,610.);
    assert(carbon.down>nitrogen.down && carbon.space<nitrogen.space);
    std::printf("HITRAN 610 Pa, 260/200 K: CO2 %.4f, N2 %.4f W/m2 to space\n",carbon.space,nitrogen.space);
    const auto dense=flux(CO2,100000.),hydrogen=flux(CO2,100000.,H2,25.);
    assert(dense.down>carbon.down && hydrogen.down>dense.down);
    assert(flux(CO2,100000.,CH4,25.).space<dense.space);
    std::printf("HITRAN 100 kPa: CO2 %.4f, CO2 + H2 %.4f W/m2 to space\n",dense.space,hydrogen.space);
    for(Gas gas:ir::lineGas) assert(flux(gas,610.).absorbed>0.);
    // The strongest band of CO2 must be near 15 micrometres.
    flux(CO2,610.);
    const auto depth=ir::absorption(c,Mixture(c.gas));
    assert(depth.lines[4]>depth.lines[7] && depth.lines[4]>depth.lines[1]);
    const auto first=ir::evaluate(c,Mixture(c.gas),true);
    const auto repeat=ir::evaluate(c,Mixture(c.gas),false);
    assert(fabs(first.space-repeat.space)<1.e-9);
    c.air=130.;
    const auto high=layerAt(c,7);
    assert(high.temperature<128. && high.temperature==profileTemperature(c,Mixture(c.gas),boundaries[7]));
}

static void checkSites(const World& scene,Vec point) {
    auto range=[&](double inertia) {
        Column c=scene.climate.at(point);
        double lo=500.,hi=0.;
        for(int i=0;i<720;++i) {
            const Sun sun(scene.seconds()+(i+.5)*solSeconds/240.);
            Climate::exchange(c,sun.flux*fmax(0.,point.dot(sun.dir)),solSeconds/240.,inertia);
            if(i>=480) { lo=fmin(lo,c.ground); hi=fmax(hi,c.ground); }
        }
        return hi-lo;
    };
    const double dust=range(42.),ref=range(207.),rock=range(1500.);
    assert(ref>70. && ref<120. && rock<ref && ref<dust);
    std::printf("Same forcing, ground swing at I=42 / 207 / 1500: %.2f / %.2f / %.2f K\n",dust,ref,rock);
    ClimateMap view;
    auto idx=cellIndex(point.longitude(),point.latitude());
    const auto& cell=scene.climate.cells[idx];
    const auto mixture=Mixture(cell.gas);
    view.update(scene.climate,Chart::pressure);
    assert(fabs(view.pixels[idx].value-mixture.pressure()/1200.)<1.e-6);
    view.update(scene.climate,Chart::temperature);
    assert(fabs(view.pixels[idx].value-(surfaceAir(cell,mixture)-133.15)/160.)<1.e-6);
    const auto before=scene.climate.budget();
    const auto a=radial(227.125*deg,17.375*deg),b=radial(227.875*deg,15.125*deg);
    assert(&scene.climate.at(a)==&scene.climate.at(b));
    assert(fabs(atlas.thermalInertia(a.longitude(),a.latitude())-92.)<.001);
    assert(fabs(atlas.thermalInertia(b.longitude(),b.latitude())-71.)<.001);
    assert(atlas.thermalInertia(0.,0.)==atlas.thermalInertia(tau,0.));
    const auto sample=[&](Vec p) {
        const auto local=scene.climate.local(p,scene.seconds());
        assert(local.valid());
        const double pressure=Mixture(local.gas).pressure();
        std::printf("MOLA %.0f m, pressure %.2f Pa, ground %.2f C, low air %.2f C\n",
            atlas.elevation(p.longitude(),p.latitude()),pressure,local.ground-273.15,layerAt(local,0).temperature-273.15);
        return local;
    };
    auto peak=sample(a),slope=sample(b),basin=sample(radial(70.*deg,-42.*deg));
    assert(Mixture(peak.gas).pressure()<Mixture(slope.gas).pressure());
    assert(Mixture(slope.gas).pressure()<Mixture(basin.gas).pressure());
    assert(peak.ground!=slope.ground && peak.nearAir!=slope.nearAir);
    assert(scene.climate.local(a,scene.seconds()).ground==peak.ground);
    compare(before,scene.climate.budget());
}

static void checkSol() {
    const double lon=267.13*deg;
    const Vec site=radial(lon,1.60*deg);
    double time=seasonTime(33.1*deg);
    time+=(10.+37./60.-Sun(time).hour(lon))*solSeconds/24.;
    World scene;
    scene.integrate(uint64_t(round(time/6.)),true);
    checkSites(scene,site);
    double fine=0.;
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
        // The measured TES cell is very dusty (I ≈ 42). Check convergence
        // separately from the reference material tested below.
        assert(crossed && ground>100. && ground<155. && nearGround>45. && upper>35.);
        if(stride==60) fine=ground;
        else assert(fabs(ground-fine)<7.);
        assert(ground>nearGround && nearGround>upper);
    }
}
int main() {
    assert(atlas.load());
    checkSpectrum();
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
               a.absorb==b.absorb && a.back==b.back && a.out==b.out &&
               a.substrate==b.substrate && a.minGround==b.minGround && a.maxGround==b.maxGround &&
               a.minAir==b.minAir && a.maxAir==b.maxAir);
    }
    compare(dst.world.climate.budget(),initial);
    std::puts("Conservation, all layers, frost, gas fractions, humidity and full climate restore passed.");
}
