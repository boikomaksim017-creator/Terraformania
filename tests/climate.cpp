#include "../src/platform/resources.hpp"
#include "../src/storage/save.hpp"
#include "../src/view/maps.hpp"
#include "geology.hpp"
#include "longterm_metrics.hpp"
#include "co2.hpp"
#include "thermal.hpp"
#include <cassert>
#include <chrono>
#include <fstream>
#include <algorithm>
#include <cstdio>
#include <string>

using namespace mars;
static double drift(double a,double b) { return fabs(a-b)/fmax(1.,fabs(b)); }
static void compare(const Budget& b,const Budget& initial) {
    assert(drift(b.water(),initial.water())<1.e-10);
    assert(drift(b.carbon(),initial.carbon())<1.e-10);
    for(int j=0;j<gasCount;++j) if(j!=Vapour && j!=CO2) {
        const double lost=j==O2 ? b.escaped-initial.escaped : 0.;
        assert(drift(b.stock(j)+lost,initial.stock(j))<1.e-10);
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
static void checkSoil() {
    // At I=200, k=0.04 and alpha=4e-8 m²/s. Test the steady upward
    // geothermal solution, energy closure and a harmonic Dirichlet wave.
    const soil::Medium m(200.);
    soil::Profile p;
    m.seed(p,210.,210.);
    const auto steady=p;
    for(double dt:{6.,3600.,solSeconds/3.}) {
        soil::Step step(m,p,dt);
        assert(fabs(step.source-step.load*210.-soil::geothermal)<1.e-9);
        step.finish(p,210.);
        for(int i=1;i<=soil::n;++i) assert(fabs(p.at(i)-steady.at(i))<1.e-9);
        const double heat=dt*(step.load*270.-step.source+soil::geothermal);
        step.finish(p,270.);
        double change=0.;
        for(int i=1;i<=soil::n;++i) change+=soil::capacity[i]*(p.at(i)-steady.at(i));
        assert(fabs(heat-change)<.001);
        p=steady;
    }
    const double delta=sqrt(4.e-8*solSeconds/(tau*.5));
    constexpr int samples=720;
    soil::Nodes inPhase{},delayed{};
    for(int tick=1;tick<=24*samples;++tick) {
        const double phase=tau*tick/samples;
        soil::Step step(m,p,solSeconds/samples);
        step.finish(p,210.+40.*cos(phase));
        if(tick<=23*samples) continue;
        for(int i=1;i<=soil::n;++i) {
            const double term=(p.at(i)-steady.at(i))*2./samples;
            inPhase[i]+=term*cos(phase);
            delayed[i]+=term*sin(phase);
        }
    }
    for(int i:{3,7,soil::tenCm}) {
        const double amplitude=hypot(inPhase[i],delayed[i]);
        const double lag=atan2(delayed[i],inPhase[i]);
        const double ratio=soil::z[i]/delta;
        std::printf("Depth %.3f m: swing %.4f K, delay %.3f sol hours\n",
                    soil::z[i],2.*amplitude,24.*lag/tau);
        assert(fabs(amplitude/(40.*exp(-ratio))-1.)<.08);
        assert(fabs(lag-ratio)<.12);
    }
    int metre=1;
    while(soil::z[metre]<1.) ++metre;
    assert(hypot(inPhase[metre],delayed[metre])<.01);
    for(const auto& cave:caverns()) {
        const soil::Contact contact(cave.axisDepth());
        assert(contact.weight>=0. && contact.weight<=1.);
        const double expected=steady.at(soil::n)+(cave.axisDepth()-soil::z[soil::n])*soil::geothermal/2.;
        assert(fabs(contact.temperature(steady)-expected)<1.e-10);
    }
}
static void checkExchange() {
    Climate air;
    auto c=air.cells[cellCount/2];
    c.ice=0; c.dry=0;
    c.ground=134;
    auto warm=c;
    Climate::exchange(warm,0.,300.);
    c.subsurface.t.fill(c.ground);
    const auto initial=c;
    Climate::exchange(c,0.,300.);
    assert(c.dry>0 && c.gas[CO2]<initial.gas[CO2]);
    assert(warm.dry<c.dry && warm.ground>c.ground);
    assert(drift(c.gas[N2],initial.gas[N2])<1.e-12);
    assert(Mixture(c.gas).fraction(c.gas[N2],N2)>Mixture(initial.gas).fraction(initial.gas[N2],N2));
    assert(drift(c.gas[CO2]+c.dry,initial.gas[CO2])<1.e-12);
    const double winter=c.dry;
    c.ground=210.;
    c.subsurface.t.fill(c.ground);
    Climate::exchange(c,450.,600.);
    assert(c.dry<winter);
    c.ice=1.;
    c.dry=0.;
    c.ground=243.;
    c.subsurface.t.fill(c.ground);
    for(auto& l:c.layers) l.temperature=230.;
    c.collectAir();
    double wet=c.gas[Vapour];
    Climate::exchange(c,230.,300.);
    assert(c.ice<1. && c.gas[Vapour]>wet);
    c.ground=162.;
    c.subsurface.t.fill(c.ground);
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
    for(int row=45;row<=48;++row) assert(atlas().polar[row*iceW]<180);
    assert(air.sheet.motion(radial(deg,-85.90*deg),air.cells).mmPerYear>0.);
    assert(Glacier::mobility(1000.,200.)>Glacier::mobility(1000.,165.));
    assert(Glacier::mobility(0.,190.)==0.);
    auto& c=air.cells[0];
    c.ice=c.dry=0.;
    c.ground=249.;
    c.frost.water.t.fill(249.); c.glacierT=249.; // heat the ice itself, not just the rock
    c.subsurface.t.fill(c.ground);
    for(auto& l:c.layers) l.temperature=235.;
    c.collectAir();
    const auto wet=c.sheetMass()+c.gas[Vapour]+c.bound+c.haze+c.strata.water();
    Climate::exchange(c,350.,300.);
    assert(c.loss>0 && c.sheetMass()<c.bulk);
    assert(fabs(c.sheetMass()+c.ice+c.gas[Vapour]+c.bound+c.haze+c.strata.water()-wet)<1.e-8);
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
        c.stratify();
        Mixture mix(c.gas);
        assert(fabs(mix.pressure()-pressure)<1.e-7);
        auto r=ir::transfer(c,mix);
        const double surface=ir::emissivity*ir::flux(c.ground);
        assert(r.down>=0 && r.space>0);
        double heating=0.;
        for(double heat:r.heating) heating+=heat;
        assert(fabs((r.toGround()-surface)+heating+r.space)<1.e-9);
        return r;
    };
    const auto carbon=flux(CO2,610.),nitrogen=flux(N2,610.);
    assert(carbon.down>nitrogen.down && carbon.space<nitrogen.space);
    std::printf("HITRAN 610 Pa, 260/200 K: CO2 %.4f, N2 %.4f W/m2 to space\n",carbon.space,nitrogen.space);
    const auto dense=flux(CO2,100000.),hydrogen=flux(CO2,100000.,H2,25.);
    assert(dense.down>carbon.down && hydrogen.down>dense.down);
    assert(flux(CO2,100000.,CH4,25.).space<dense.space);
    std::printf("HITRAN 100 kPa: CO2 %.4f, CO2 + H2 %.4f W/m2 to space\n",dense.space,hydrogen.space);
    for(Gas gas:ir::lineGas) assert(flux(gas,610.).down>0.);
    // The strongest band of CO2 must be near 15 micrometres.
    flux(CO2,610.);
    const auto depth=ir::absorption(c,Mixture(c.gas));
    assert(depth[3][4]>depth[3][7] && depth[3][4]>depth[3][1]);
    c.layers.back().temperature=118.;
    c.collectAir();
    assert(layerAt(c,7).temperature==118.);
}

static void checkTransport() {
    Column c;
    c.gas[CO2]=610./gravity;
    c.nearAir=c.air=200.;
    c.stratify();
    auto& p=c.layers;
    const auto warm=ir::transfer(c,Mixture(c.gas));
    p[3].temperature+=25.;
    c.collectAir();
    const auto hot=ir::transfer(c,Mixture(c.gas));
    assert(hot.down>warm.down && hot.space>warm.space);
    assert(hot.heating[3]<warm.heating[3] && hot.heating[2]>warm.heating[2]);
    assert(layerAt(c,2).temperature==200. && layerAt(c,3).temperature==225.);
    double height=0.;
    for(int j=0;j<layerCount;++j) {
        const auto view=layerAt(c,j);
        assert(fabs(view.base-height)<1.e-6 && view.base<view.centre && view.centre<view.top);
        assert(drift(view.pressure,610.*sigmaGrid.mid[j])<1.e-12);
        height=view.top;
    }
    const double ratio=vertical::adiabatic(Mixture(p[1].gas),-sigmaGrid.logStep[2]);
    assert(ratio<1. && fabs(ratio*vertical::adiabatic(Mixture(p[1].gas),sigmaGrid.logStep[2])-1.)<1.e-14);
    auto mix=[](Profile& layers,double dt) {
        vertical::Transport transport(layers,dt,0.,0.);
        transport.solve(layers,dt,0.);
        transport.finish(layers,0.);
        return transport.flow[2];
    };
    Profile cold=p,stable=p;
    cold[2].temperature=180.; stable[2].temperature=220.;
    auto energy=[](const Profile& layers) {
        double sum=0.;
        for(auto& l:layers) sum+=l.heat();
        return sum;
    };
    const double heat=energy(cold);
    const double convection=mix(cold,300.),diffusion=mix(stable,300.);
    assert(convection>diffusion && diffusion>0.);
    assert(drift(energy(cold),heat)<1.e-13);
    assert(cold[1].temperature<200. && cold[2].temperature>180.);
    assert(stable[1].temperature>200. && stable[1].temperature-200.<200.-cold[1].temperature);
    assert(cold[2].temperature/cold[1].temperature<ratio);
    p[1].gas[N2]=.001; p[1].gas[CO2]-=.001;
    p[1].cloud=.002;
    c.collectAir();
    assert(layerAt(c,1).partial[N2]>0. && layerAt(c,2).partial[N2]==0.);
    const auto before=c;
    mix(p,120.);
    c.collectAir();
    assert(p[2].gas[N2]>0. && p[2].cloud>0.);
    assert(drift(before.air,c.air)<1.e-12 && drift(before.haze,c.haze)<1.e-12);
    for(int j=0;j<gasCount;++j) assert(drift(before.gas[j],c.gas[j])<1.e-12);
    const auto saved=c;
    vertical::move(c.layers[2],c.layers[1],.2);
    vertical::remap(c.layers);
    c.collectAir();
    assert(drift(saved.air,c.air)<1.e-12);
    for(int j=0;j<gasCount;++j) assert(drift(saved.gas[j],c.gas[j])<1.e-12);
    Stratum wet=p[0];
    wet.temperature=175.;
    wet.gas[Vapour]=.0001;
    const double initialVapour=wet.gas[Vapour],ice=wet.cloud,capacity=wet.capacity();
    const double condensed=vertical::condense(wet,610.);
    assert(condensed>0. && wet.temperature>175.);
    assert(fabs(wet.gas[Vapour]+wet.cloud-initialVapour-ice)<1.e-12);
    assert(fabs((wet.temperature-175.)*capacity-condensed*latentH2O)<1.e-9);
    // Test an unsaturated, very shallow volume and the ice-covered case.
    for(double dt:{6.,360.,3600.,solSeconds/3.}) {
        const double bound=.01,vapour=.00002,saturated=.0001;
        const double bind=vertical::adsorb(bound,vapour,saturated,0.,dt);
        assert(bind>0. && bind<vapour);
        const double finalGoal=.38*(vapour-bind)/saturated;
        assert(fabs(bind-dt*(finalGoal-bound-bind)/(8.*solSeconds))<1.e-14);
        assert(vertical::adsorb(bound,vapour,saturated,1.,dt)==0.);
        assert(vertical::adsorb(bound,0.,saturated,0.,dt)<0.);
    }
    // No constant sublimation ceiling. Latent cooling feeds back on
    // vapour demand and an exhausted reservoir cannot supply extra ice.
    Column site;
    site.ice=1.;
    constexpr double inventory=1.e-5,kgPerPa=.00011,interval=3600.;
    auto water=[&](double ground,double effective) {
        const auto w=vertical::surfaceWater(site,inventory,kgPerPa,ground,effective,interval);
        const double t=ground+w.total()*latentH2O/effective;
        const double demand=(kgPerPa*saturationPa(t)-inventory)*interval/(6000.+interval);
        assert(fabs(w.frost+fmin(site.ice,demand))<1.e-11);
        assert(w.total()<=inventory && w.bound>=-site.bound);
        return -w.frost;
    };
    const double warmIce=water(265.,1.e5);
    assert(warmIce>water(265.,1.e4) && warmIce>water(255.,1.e5));
    site.ice=1.e-6;
    assert(water(265.,1.e5)==site.ice);
    site.ice=0.;
    assert(water(265.,1.e5)==0.);
    std::puts("Independent slabs: enthalpy, species, convection, stable inversion, adiabatic displacement, ice, IR passed.");
}

static void checkSites(const World& scene,Vec point) {
    auto range=[&](double inertia) {
        Column c=scene.climate.at(point);
        double lo=500.,hi=0.;
        for(int i=0;i<720;++i) {
            const Sun sun(scene.seconds()+(i+.5)*solSeconds/240.);
            const double mu=fmax(0.,point.dot(sun.dir));
            Climate::exchange(c,sun.flux*mu,solSeconds/240.,inertia,nullptr,0,sun.time,nullptr,nullptr,mu);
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
    assert(fabs(atlas().thermalInertia(a.longitude(),a.latitude())-92.)<.001);
    assert(fabs(atlas().thermalInertia(b.longitude(),b.latitude())-71.)<.001);
    assert(atlas().thermalInertia(0.,0.)==atlas().thermalInertia(tau,0.));
    const auto sample=[&](Vec p) {
        const auto local=scene.climate.local(p,scene.seconds());
        assert(local.valid());
        const double pressure=Mixture(local.gas).pressure();
        std::printf("MOLA %.0f m, pressure %.2f Pa, ground %.2f C, low air %.2f C\n",
            atlas().elevation(p.longitude(),p.latitude()),pressure,local.ground-273.15,layerAt(local,0).temperature-273.15);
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
    double fine=0.,fineLow=0.,fineHigh=0.;
    for(uint64_t stride:{60u,600u}) {
        World w=scene;
        double low[3]={500,500,500},high[3]{};
        bool crossed=false;
        for(uint64_t ticks=0;ticks*6.<solSeconds;ticks+=stride) {
            const auto& c=w.climate.at(site);
            double sample[]={c.ground,layerAt(c,0).temperature,layerAt(c,1).temperature};
            if(!ticks) {
                std::printf("1.60 N 267.13 E, Ls %.2f, hour %.2f: ground %.2f C, low air %.2f C, second layer %.2f C\n",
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
        if(stride==60) { fine=ground; fineLow=nearGround; fineHigh=upper; }
        else {
            assert(fabs(ground-fine)<7.);
            assert(fabs(nearGround-fineLow)<7. && fabs(upper-fineHigh)<7.);
        }
        assert(ground>nearGround && nearGround>upper);
    }
}
// Two independent trajectories, with identical calendar steps. Keep this
// error separate from scheduling differences between Y and hourly CPU.
static void compareSeason(const World& cpu,const World& hybrid) {
    assert(cpu.ticks==hybrid.ticks);
    double cloud=0.,drops=0.,optical=0.,velocity=0.;
    double ground=0.,air=0.,dry=0.,water=0.,extreme=0.;
    for(int i=0;i<cellCount;++i) {
        const auto& x=cpu.climate.cells[i]; const auto& y=hybrid.climate.cells[i];
        assert(x.valid() && y.valid());
        ground=fmax(ground,fabs(x.ground-y.ground));
        extreme=fmax(extreme,fmax(fabs(x.minGround-y.minGround),fabs(x.maxGround-y.maxGround)));
        dry=fmax(dry,fabs(x.dry-y.dry));
        water=fmax(water,fmax(fabs(x.ice-y.ice),fabs(x.bound-y.bound)));
        optical=fmax(optical,fabs(optics::depth(x)-optics::depth(y)));
        for(int j=0;j<layerCount;++j) {
            velocity=fmax(velocity,hypot(x.wind[j].east-y.wind[j].east,x.wind[j].north-y.wind[j].north));
            cloud=fmax(cloud,fabs(x.layers[j].cloud-y.layers[j].cloud));
            drops=fmax(drops,fabs(x.layers[j].drops-y.layers[j].drops));
            air=fmax(air,fabs(x.layers[j].temperature-y.layers[j].temperature));
        }
    }
    const auto a=cpu.climate.budget(),b=hybrid.climate.budget();
    const double dp=fabs(a.meanPressure()-b.meanPressure());
    std::printf("Column Y vs CPU: max ground %.6g K, daily extremes %.6g K, air %.6g K, "
                "CO2 %.6g kg/m2, H2O %.6g kg/m2, pressure %.6g Pa\n",ground,extreme,air,dry,water,dp);
    std::printf("Cloud Y vs CPU: max condensate %.6g kg/m2, drops %.6g kg/m2, visible depth %.6g\n",
                cloud,drops,optical);
    // 10 mg/m2 of ice is about 0.0074 visible depth. Separately bound
    // the change in direct vertical transmittance of the whole column.
    std::printf("Wind Y vs CPU: max velocity error %.8g m/s\n",velocity);
    std::fflush(stdout);
    assert(velocity<.001);
    assert(cloud<1.e-5 && drops<1.e-5 && optical<.01);
    assert(ground<.05 && extreme<.05 && air<.1 && dry<.01 && water<.001 && dp<.001);
    for(int pole=0;pole<2;++pole)
        assert(fabs(a.cap[pole]-b.cap[pole])<1.e-6*a.carbon());
}

int main() {
    std::setvbuf(stdout,nullptr,_IONBF,0);
    assert(loadPlanet());
    checkSoil();
    checkGeology();
    checkSpectrum();
    checkTransport();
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
    World continuous,accelerated=w;
    testco2::Device compute;
    assert(compute.init(true)==co2::Status::ready);
    Climate::Hybrid hybrid(compute);
    for(int season=0;season<4;++season) {
        w.nextSeason();
        accelerated.nextSeason(&hybrid);
        assert(hybrid.status==co2::Status::ready && hybrid.batches);
        compare(accelerated.climate.budget(),initial);
        checkAccounts(accelerated);
        compareSeason(w,accelerated);
        const auto balance=w.climate.budget();
        compare(balance,initial);
        // Replay at the fastest continuous speed (one hour per update) up
        // to the very same tick. A warm bias can erase the winter cap even
        // if conservation alone still passes.
        // Retain the full hourly CPU reference. Replay selected ordinary
        // steps through the shader from exactly the same world and time.
        for(unsigned j=0;continuous.ticks<w.ticks;++j) {
            const auto remaining=w.ticks-continuous.ticks;
            if(j%256==0 || remaining<=600) {
                auto replay=continuous;
                replay.integratePart(remaining,false,&hybrid);
                continuous.integratePart(remaining,false);
                testco2::compareColumns(continuous,replay,true);
                assert(hybrid.status==co2::Status::ready);
            } else continuous.integratePart(remaining,false);
        }

        // Use the same seasonal criteria as the resumable 1..100 year
        // experiment, including 72 regional inventories and local maxima.
        const auto report=longterm::compare(continuous,w,initial,season+1,false,60);
        std::printf("%s%s",longterm::heading,report.c_str());
        assert(report.find(",FAIL\n")==std::string::npos);
        const auto hourly=continuous.climate.budget();
        compare(hourly,initial);
        checkAccounts(w);
        checkAccounts(continuous);
        double maxStone=0.,maxSheet=0.;
        for(int i=0;i<cellCount;++i) {
            const auto& cold=w.climate.cells[i]; const auto& warm=continuous.climate.cells[i];
            assert(cold.stones.valid() && warm.stones.valid() && cold.frost.valid() && warm.frost.valid());
            for(int j=0;j<thermal::types*thermal::sizes;++j)
                maxStone=fmax(maxStone,fabs(cold.stones.items[j].skin-warm.stones.items[j].skin));
            if(cold.sheetMass()>0. && warm.sheetMass()>0.)
                maxSheet=fmax(maxSheet,fabs(cold.frost.water.t.back()-warm.frost.water.t.back()));
        }
        std::printf("Thermal max Y-hourly differences: stones %.5g K, sheet base %.5g K\n",maxStone,maxSheet);
        std::printf("H2O liquid Y/hourly kg surface %.8g/%.8g pore %.8g/%.8g cave %.8g/%.8g drops %.8g/%.8g vapour %.8g/%.8g\n",
            balance.surfaceLiquid,hourly.surfaceLiquid,balance.bedLiquid,hourly.bedLiquid,
            balance.caveLiquid,hourly.caveLiquid,balance.cloudLiquid,hourly.cloudLiquid,
            balance.gas[Vapour],hourly.gas[Vapour]);
        double extreme=0.,maxPressure=0.,maxIce=0.,wall10=0.,wall20=0.;
        for(int id=0;id<caveCount;++id) {
            const auto& a=w.climate.caves[id]; const auto& other=continuous.climate.caves[id];
            const auto& plan=cave::plans()[id];
            assert(a.valid(plan) && other.valid(plan));
            maxIce=fmax(maxIce,fabs(a.ice()-other.ice()));
            for(int j=0;j<cave::rooms;++j) {
                for(int f=0;f<cave::faces;++f) {
                    const auto& x=a.zone[j].skin[f]; const auto& y=other.zone[j].skin[f];
                    wall10=fmax(wall10,fabs(x.middle-y.middle));
                    wall20=fmax(wall20,fabs(x.inner-y.inner));
                }
                extreme=fmax(extreme,fabs(a.zone[j].air.t-other.zone[j].air.t));
                maxPressure=fmax(maxPressure,fabs(a.zone[j].pressure(plan.room[j])-other.zone[j].pressure(plan.room[j])));
            }
        }
        std::printf("Rock max Y-hourly at 10/20 cm: %.6g / %.6g K\n",wall10,wall20);
        std::printf("Cave max Y-hourly differences: %.3f K / %.3f Pa / %.5g kg frost per cave\n",extreme,maxPressure,maxIce);
        std::printf("H2O in caves, seasonal %.6g kg, hourly %.6g kg\n",balance.caveIce,hourly.caveIce);
        assert(maxStone==0. && maxSheet==0. && extreme==0. && maxPressure==0.);
        assert(wall10==0. && wall20==0. && maxIce==0. && balance.caveIce==hourly.caveIce);
        assert(balance.meanPressure()==hourly.meanPressure());
        const auto point=radial(85.5*deg,43.5*deg);
        const auto& fast=w.climate.at(point);
        const auto& fine=continuous.climate.at(point);
        assert(fine.valid() && fast.valid() && fine.strata.bed[9].lens>0.);
        for(int j=0;j<soil::beds;++j)
            assert(fabs(fine.strata.bed[j].water()-fast.strata.bed[j].water())<1.);
        std::printf("Utopia Y/hourly, ground K %.3f..%.3f / %.3f..%.3f, ice kg/m2 %.6f / %.6f, surface pore ice %.6g / %.6g\n",
            fast.minGround,fast.maxGround,fine.minGround,fine.maxGround,fast.strata.ice(),fine.strata.ice(),
            fast.strata.bed[0].pore,fine.strata.bed[0].pore);
        assert(balance.escaped>0 && drift(hourly.escaped,balance.escaped)<.01);
        assert(balance.cap[0]==hourly.cap[0] && balance.cap[1]==hourly.cap[1]);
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
    selectSection(1.7); selectSection(-1.);
    for(int i=0;i<cellCount;++i) {
        const auto& c=w.climate.cells[i];
        assert(c.strata.water()==frozen[i].strata.water() && c.strata.stone==frozen[i].strata.stone);
        assert(c.gas==frozen[i].gas && c.ice==frozen[i].ice && c.ground==frozen[i].ground && c.subsurface.t==frozen[i].subsurface.t);
    }
    const auto path=std::filesystem::temp_directory_path()/("mars7-"+
        std::to_string(std::chrono::steady_clock::now().time_since_epoch().count())+".mars");
    Save src,dst;
    src.world=w;
    assert(storage::write(path,src) && storage::read(path,dst));
    assert(std::filesystem::remove(path));
    src.world.integrate(15000); dst.world.integrate(15000);
    assert(src.world.climate.sheet.h==dst.world.climate.sheet.h);
    assert(!std::equal(w.climate.sheet.h.begin(),w.climate.sheet.h.end(),atlas().polar.begin()));
    Save bad=dst;
    bad.world.climate.cells[2].layers[4].temperature=-5.;
    assert(!storage::write(path,bad));
    bad=dst;
    bad.world.climate.cells[7].layers[7].gas[CO2]+=1.;
    assert(!storage::write(path,bad));
    bad=dst;
    bad.world.climate.sheet.h[4]=-1.;
    assert(!storage::write(path,bad));
    for(int i=0;i<cellCount;++i) {
        const auto& a=src.world.climate.cells[i];
        const auto& b=dst.world.climate.cells[i];
        for(int j=0;j<layerCount;++j) {
            assert(a.wind[j].east==b.wind[j].east && a.wind[j].north==b.wind[j].north &&
                   a.layers[j].gas==b.layers[j].gas && a.layers[j].temperature==b.layers[j].temperature &&
                   a.layers[j].cloud==b.layers[j].cloud);
        }
        assert(a.gas==b.gas && a.air==b.air && a.ground==b.ground && a.dry==b.dry &&
               a.ice==b.ice && a.bound==b.bound && a.haze==b.haze && a.dust==b.dust &&
               a.core==b.core && a.bulk==b.bulk && a.loss==b.loss && a.nearAir==b.nearAir &&
               a.pending==b.pending && a.sunlight==b.sunlight &&
               a.subsurface.t==b.subsurface.t && a.minGround==b.minGround && a.maxGround==b.maxGround &&
               a.minAir==b.minAir && a.maxAir==b.maxAir);
    }
    compare(dst.world.climate.budget(),initial);
    std::puts("Conservation, all layers, frost, gas fractions, humidity and full climate restore passed.");
}
