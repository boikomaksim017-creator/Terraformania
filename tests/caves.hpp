#pragma once
#include "../src/sim/core/world.hpp"
#include <cassert>
#include <cstdio>

namespace mars {
inline void checkCaveWind() {
    using namespace cave;
    // Equal-height pressure taps isolate the wind term from buoyancy.
    // Keep the areas and real azimuth of the first simulated cavity.
    auto plan=plans()[0];
    for(auto& room:plan.room) room.centre=0.;
    for(auto& link:plan.passage) link.level=0.;
    const Site site{{},3.*plan.area,plan.elevation,1.,207.};
    for(const Gas species:{CO2,N2}) for(double p:{610.,6000.,100000.}) {
        Column c;
        c.gas[species]=p/gravity;
        c.air=c.nearAir=220.;
        c.stratify();
        CaveState initial;
        for(int j=0;j<rooms;++j) {
            auto& air=initial.zone[j].air;
            air.t=c.nearAir;
            air.gas[species]=p*plan.room[j].volume*gases[species].molar/(gasConstant*air.t);
        }
        auto run=[&](double along,double across,Ports ports) {
            c.wind[0]={along*plan.east+across*plan.north,along*plan.north-across*plan.east};
            c.wind[1]={-100.,100.}; // only the layer at the mouth drives the vents
            Outside env(c,site,plan.elevation);
            auto s=initial;
            auto total=[&]() {
                double kg=env.air.gas[species],energy=env.air.heat();
                for(const auto& z:s.zone) {
                    kg+=z.air.gas[species];
                    energy+=z.air.heat();
                }
                return std::array<double,2>{kg,energy};
            };
            const auto before=total();
            s.ventilate(plan,env,60.,ports);
            s.ventilate(plan,env,60.,ports,true);
            const auto after=total();
            for(int j=0;j<2;++j) assert(fabs(after[j]/before[j]-1.)<1.e-13);
            assert(fabs(s.wind-hypot(along,across))<1.e-12 && env.p==s.outside);
            return s;
        };
        const auto calm=run(0.,0.,{}),crosswind=run(0.,20.,{});
        // Buoyant counterflow uses sqrt(delta density). Tiny rounding
        // differences in density scale with the initial pressure.
        assert(fabs(calm.entry.net)<1.e-7 && calm.entry.both<1.e-6*crosswind.entry.both);
        for(int i=0;i<2;++i)
            assert(fabs(calm.leak[i].net)<1.e-7 && calm.leak[i].both<1.e-6*crosswind.leak[i].both);
        const auto forward=run(20.,0.,{0.,1.}),reverse=run(-20.,0.,{0.,1.});
        assert(forward.leak[0].net>0. && forward.leak[1].net<0.);
        assert(reverse.leak[0].net<0. && reverse.leak[1].net>0.);
        assert(crosswind.entry.both>calm.entry.both && fabs(crosswind.entry.net)<1.e-7);
        for(auto f:crosswind.leak) assert(f.both>0. && fabs(f.net)<1.e-7);
        const auto closed=run(20.,0.,{0.,0.});
        assert(closed.entry.net==0. && closed.entry.both==0.);
        for(auto f:closed.leak) assert(f.net==0. && f.both==0.);
        // Follow a finite tracer and a temperature anomaly for one hour.
        // Commit each exchange into the lower layer, including the
        // periods after the wind reverses and then stops.
        auto trace=[&](double speed) {
            auto column=c;
            auto s=initial;
            auto& hub=s.zone[1].air;
            hub.gas[CH4]=.1;
            hub.t+=5.;
            auto inventory=[&]() {
                const auto& layer=column.layers[0];
                std::array<double,3> sum={site.area*layer.gas[species],site.area*layer.gas[CH4],
                                          site.area*layer.heat()};
                for(const auto& z:s.zone) {
                    sum[0]+=z.air.gas[species];
                    sum[1]+=z.air.gas[CH4];
                    sum[2]+=z.air.heat();
                }
                return sum;
            };
            const auto first=inventory();
            for(int step=0;step<60;++step) {
                column.wind[0]={step<20 ? speed : step<40 ? -speed : 0.,0.};
                Outside env(column,site,plan.elevation);
                s.ventilate(plan,env,60.);
                s.ventilate(plan,env,60.,{},true);
                env.commit(column);
                assert(s.wind==fabs(column.wind[0].east));
                const auto current=inventory();
                for(int j=0;j<3;++j) assert(fabs(current[j]/first[j]-1.)<1.e-12);
            }
            return column.layers[0].gas[CH4]*site.area;
        };
        const double passive=trace(0.),forced=trace(20.);
        assert(forced>passive && passive>=0. && forced<=.1);
        if(species==CO2) std::printf("Cave wind %.0f Pa, cracks +/-20 m/s: %.7g %.7g / %.7g %.7g kg/s; "
            "shaft counterflow %.7g kg/s, tracer calm/wind %.7g/%.7g kg\n",p,
            forward.leak[0].net,forward.leak[1].net,reverse.leak[0].net,reverse.leak[1].net,
            crosswind.entry.both,passive,forced);
    }
}

inline void checkCaveExchange(World& w) {
    using namespace cave;
    checkCaveWind();
    for(int id=0;id<caveCount;++id) {
        const auto& g=plans()[id];
        double sky=0.;
        for(auto& room:g.room) {
            assert(room.volume>0. && room.centre>0.);
            for(const auto& part:room.part) {
                sky+=part.sky;
                assert(part.depth>soil::z[1] && part.depth<soil::z[soil::n]);
                assert(part.area>0. && part.sky>=0. && part.sky<part.area);
            }
        }
        assert(fabs(sky-g.mouth)<1.e-9*g.mouth);
        for(auto& throat:g.passage) assert(throat.area>0. && throat.level>0. && throat.height>0.);
    }
    const auto& plan=plans()[0]; const auto& geom=caverns()[0];
    const auto& site=grid()[cellIndex(geom.site.longitude(),geom.site.latitude())];
    const auto axis=geom.section(0,0.,0.);
    assert(geom.sunlit(axis,geom.site) && !geom.sunlit(axis,geom.site*(-1.)));
    assert(!geom.sunlit(axis,unit(geom.site+geom.north*2.)));
    Sun sun;
    sun.dir=geom.site;
    const auto noon=LightBudget(plan,geom,sun,Sky(sun),.7);
    assert(noon.watts[faces+Floor]>0. && fabs(noon.power/(.7*sun.flux*plan.mouth)-1.)<2.e-6);
    sun.dir=geom.site*(-1.);
    assert(LightBudget(plan,geom,sun,Sky(sun),.7).power==0.);

    // A seasonal coarse interval still ends in real daylight or
    // darkness at each opening, including far from the camera.
    {
        auto coarse=w;
        constexpr uint64_t ticks=uint64_t(solSeconds/6.)/3;
        assert(coarse.climate.caves[0].zone[0].install(plan.room[0],400.,400.*3617.));
        auto hourly=coarse;
        // Two real calendar batches and the remaining short interval.
        for(int batch=0;batch<2;++batch)
            assert(coarse.integratePart(uint64_t(4.*solSeconds/6.),true)==2400);
        coarse.integrate(ticks-4800,true);
        hourly.integrate(ticks);
        const auto& a=coarse.climate.caves[0].zone[0];
        const auto& b=hourly.climate.caves[0].zone[0];
        assert(a.test.remaining==0. && b.test.remaining==0. && a.test.spent==b.test.spent);
        std::printf("Gallery pulse Y-hourly: body %.6g, wall %.6g / %.6g / %.6g K, frost %.6g kg\n",
                    a.test.body.skin-b.test.body.skin,a.test.patch.t-b.test.patch.t,
                    a.test.patch.middle-b.test.patch.middle,a.test.patch.inner-b.test.patch.inner,
                    a.test.patch.ice-b.test.patch.ice);
        assert(a.test.patch.inner==b.test.patch.inner && a.test.patch.ice==b.test.patch.ice);
        const Sun last(ticks*6.-3.*(ticks-4800));
        int night=0,day=0;
        for(int id=0;id<caveCount;++id) {
            double q=0.;
            const auto& light=coarse.climate.caves[id].light;
            assert(light==hourly.climate.caves[id].light);
            for(double value:light) q+=value;
            const double angle=caverns()[id].site.dot(last.dir);
            if(angle<0.) { assert(q==0.); ++night; }
            if(angle>.1 && q>0.) ++day;
        }
        assert(day>0 && night>0);
    }

    // Reservoir flows at equal total pressure, then after a pressure pulse.
    for(double p:{610.,6000.,100000.}) {
        Parcel a,b;
        a.t=245.; b.t=180.;
        a.gas[N2]=p*2.*gases[N2].molar/(gasConstant*a.t);
        b.gas[CO2]=p*2.*gases[CO2].molar/(gasConstant*b.t);
        const double heat=a.heat()+b.heat(),nitrogen=a.gas[N2];
        const Passage opening{.13,0.,.5};
        auto still=a,lower=b;
        assert(connect(still,2.,0.,lower,2.,0.,opening,60.,{},true).both==0.);
        const auto f=connect(a,2.,0.,b,2.,0.,opening,60.);
        assert(f.both>0. && a.gas[CO2]>0. && b.gas[N2]>0.);
        assert(fabs((a.heat()+b.heat())/heat-1.)<1.e-13);
        assert(fabs(a.gas[N2]+b.gas[N2]-nitrogen)<1.e-11);
        assert(connect(still,1.,0.,lower,2.,0.,opening,10.).net>0.);
    }

    auto base=w.climate.at(geom.site);
    auto sample=w.climate.caves[0];
    sample.zone[0].air.gas[CH4]=.5; // finite tracer pulse, no continuous source
    sample.zone[1].air.gas[Vapour]+=.15;
    sample.zone[1].skin[Floor].t=159.;
    sample.zone[0].skin[Ceiling].t=246.;
    sample.zone[0].skin[Ceiling].ice=.01;
    auto run=[&](Ports ports) {
        Column c=base;
        auto local=site;
        local.area=plan.area*3.;
        c.wind.front()={6.,-8.};
        Outside ext(c,local,plan.elevation);
        const auto before=ext.air;
        const double initial=ext.p;
        auto s=sample;
        const auto& beam=noon;
        const double dt=600.,infrared=30.;
        const auto medium=c.medium(site.inertia);
        const double emitted=s.exchange(plan,c,ext,beam,infrared,dt,medium,ports);
        assert(s.valid(plan));
        assert(s.zone[1].skin[Floor].ice>0. && s.zone[0].skin[Ceiling].ice<.01);
        assert(s.zone[1].skin[Floor].t>159. && s.zone[0].skin[Ceiling].t<246.);
        assert(s.zone[1].air.gas[CH4]>0.);
        // Compare small changes instead of subtracting the entire geothermal reservoir.
        double stored=ext.air.heat()-before.heat();
        Inventory delta{};
        for(int k=0;k<gasCount;++k) delta[k]=ext.air.gas[k]-before.gas[k];
        for(int j=0;j<rooms;++j) {
            const auto& a=sample.zone[j]; const auto& b=s.zone[j];
            stored+=b.air.heat()-a.air.heat();
            const double talus=.08*plan.room[j].part[Floor].area;
            stored+=b.stones.energy(talus,thermal::debris)-a.stones.energy(talus,thermal::debris);
            for(int k=0;k<gasCount;++k) delta[k]+=b.air.gas[k]-a.air.gas[k];
            for(int f=0;f<faces;++f) {
                const auto& part=plan.room[j].part[f];
                stored+=energy(b.skin[f],part)-energy(a.skin[f],part);
            }
        }
        const double ice=s.ice()-sample.ice();
        stored-=ice*latentH2O;
        delta[Vapour]+=ice;
        for(int j=0;j<soil::beds;++j) {
            const double moved=(c.strata.bed[j].vapour-base.strata.bed[j].vapour)*ext.area;
            delta[Vapour]+=moved;
            stored+=moved*soil::waterCp*c.meanBed(j);
        }
        for(int i=1;i<=soil::n;++i) stored+=medium.heat[i]*ext.area*(c.node(i)-base.node(i));
        const double received=dt*((beam.power+infrared*plan.mouth)*ports.shaft-emitted);
        std::printf("Cave opening %.0f, cracks %.0f: net %.5g kg/s, dE residual %.6g J, dH2O %.3g kg\n",
                    ports.shaft,ports.cracks,s.entry.net,stored-received,delta[Vapour]);
        for(double d:delta) assert(fabs(d)<1.e-8);
        assert(fabs(stored-received)<5.);
        assert(ext.p==initial);
        double total=0.;
        for(auto q:s.light) total+=q;
        assert(total==beam.power*ports.shaft);
        if(ports.shaft==0. && ports.cracks==0.) assert(ext.air.gas==before.gas && ext.air.t==before.t && emitted==0.);
        if(ports.cracks) assert(s.leak[0].both>0.);
        return ext.air.gas[CH4]-before.gas[CH4];
    };
    assert(run({0.,0.})==0.);
    const double leak=run({0.,1.});
    assert(leak>0. && run({1.,1.})>0.);
    // Turn the illumination off and test thermal memory of the floor.
    auto test=[&](bool pulse) {
        auto c=base;
        auto s=w.climate.caves[0];
        Outside env(c,site,plan.elevation);
        for(int i=0;i<4;++i)
            s.exchange(plan,c,env,!i && pulse ? noon : LightBudget{},0.,600.,c.medium(site.inertia));
        return s.zone[1].skin[Floor].t;
    };
    assert(test(true)>test(false));
}
} // namespace mars
