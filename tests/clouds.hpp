#pragma once
#include "../src/sim/step/climate.hpp"
#include <cassert>
#include <cstdio>

namespace mars {
inline void checkClouds() {
    using namespace optics;
    // Analytic limits: vacuum, pure absorption, conservative scattering,
    // a very opaque cloud and the zero-depth limit at grazing incidence.
    for(double path:{1.,1.66,22.}) {
        for(double thickness:{0.,1.e-12,.01,1.,1.e4}) {
            const auto beam=slab(thickness,0.,path);
            const auto scattering=slab(0.,thickness,path);
            assert(fabs(beam.t-exp(-thickness*path))<1.e-12 && beam.r==0.);
            assert(scattering.loss==0. && fabs(scattering.t+scattering.r-1.)<1.e-12);
            const auto mixed=slab(thickness,2.*thickness,path);
            assert(mixed.t>=0. && mixed.r>=0. && mixed.loss>=0.);
            assert(fabs(mixed.t+mixed.r+mixed.loss-1.)<1.e-12);
        }
    }
    // With equal initial temperatures, mixing gas cannot create a
    // temperature difference just because one cell carries a cloud.
    for(double t:{205.,250.}) {
        Stratum a,b;
        a.gas[CO2]=.04;
        b.gas[N2]=.13;
        a.cloud=.005; a.drops=.002;
        b.temperature=t;
        const double initialHeat=a.heat()+b.heat();
        Inventory incoming{};
        for(int k=0;k<gasCount;++k) incoming[k]=.25*(a.gas[k]+b.gas[k]);
        const double energy=.25*(a.gasHeat()+b.gasHeat());
        a.mixGas(.5,incoming,1.,energy);
        b.mixGas(.5,incoming,1.,energy);
        assert(a.cloud==.005 && a.drops==.002 && b.cloud==0. && b.drops==0.);
        assert(fabs(initialHeat-a.heat()-b.heat())<1.e-9);
        if(t==205.) assert(fabs(a.temperature-b.temperature)<1.e-10);
        else assert(a.temperature>205. && b.temperature<250.);
    }
    Column clear;
    clear.ground=260.;
    clear.nearAir=clear.air=205.;
    clear.gas[CO2]=610./gravity;
    clear.stratify();
    // Isolate material exchange from adiabatic work. A mixed column
    // initially isothermal must stay isothermal in every layer.
    for(double mass:{.004,.03}) {
        auto p=clear.layers;
        p[0].cloud=mass;
        p[0].drops=.25*mass;
        p[1].gas[N2]=.5*p[1].gas[CO2];
        p[1].gas[CO2]*=.5;
        double before=0.,after=0.,water=0.,liquid=0.;
        for(auto& l:p) {
            l.temperature=205.;
            before+=l.heat();
        }
        vertical::Transport transport(p,120.,205.,0.);
        for(auto& r:transport.ratio) r=1.;
        transport.solve(p,120.,0.);
        transport.finish(p,205.);
        for(const auto& l:p) {
            assert(fabs(l.temperature-205.)<1.e-10);
            water+=l.cloud;
            liquid+=l.drops;
            after+=l.heat();
        }
        assert(p[1].cloud>0. && p[1].drops>0.);
        assert(fabs(mass-water)<1.e-13 && fabs(liquid-.25*mass)<1.e-13);
        assert(fabs(after-before)<1.e-6);
    }
    auto ice=clear;
    ice.layers[4].cloud=.004;
    ice.collectAir();
    auto drops=ice;
    drops.layers[4].drops=.004;
    drops.collectAir();
    auto mixed=ice;
    mixed.layers[4].drops=.001;
    mixed.collectAir();
    assert(depth(ice)>depth(mixed) && depth(mixed)>depth(drops) && depth(clear)==0.);
    const auto bare=diagnose(clear,500.,.8),snow=diagnose(ice,500.,.8);
    const auto dark=diagnose(clear,0.,0.),overcast=diagnose(ice,0.,0.);
    assert(snow.reflected>bare.reflected && snow.absorbed<bare.absorbed);
    assert(overcast.surface>dark.surface && overcast.outgoing<dark.outgoing);
    assert(overcast.cloud==snow.cloud && overcast.reflected==0. && overcast.absorbed==0.);
    assert(overcast.layer[4]!=dark.layer[4] && snow.layer[4]!=bare.layer[4]);
    const auto direct=solve(clear,500.,1.,0.);
    assert(solve(clear,500.,.1,0.).direct<direct.direct);
    assert(solve(ice,500.,1.,0.).direct<direct.direct);
    // Air composition and column mass independently affect scattering,
    // without prescribing a fraction of the incoming solar power.
    auto nitrogen=clear;
    nitrogen.gas[CO2]=0.; nitrogen.gas[N2]=clear.gas[CO2];
    nitrogen.stratify();
    const auto thin=solve(nitrogen,500.,1.,0.);
    assert(thin.air==0. && thin.reflected>0. && direct.air>thin.air);
    nitrogen.gas[N2]*=100.;
    nitrogen.stratify();
    assert(solve(nitrogen,500.,1.,0.).reflected>thin.reflected);
    double error=0.;
    for(auto c:{clear,ice,drops,mixed,nitrogen}) {
        for(double scale:{.001,1.,100.,1.e5}) {
            c.layers[5].cloud=scale*.001;
            c.collectAir();
            for(double mu:{0.,.0001,.05,.5,1.}) {
                const double flux=mu*2900.;
                const auto check=diagnose(c,flux,mu);
                double net=check.surface;
                for(double heat:check.layer) net+=heat;
                error=fmax(error,fabs(net-check.net));
                assert(std::isfinite(net) && fabs(net-check.net)<1.e-8);
                for(double albedo:{0.,.6,1.}) {
                    const auto sw=solve(c,flux,mu,albedo);
                    assert(sw.ground>=0. && sw.reflected>=0. && sw.direct<=sw.ground+1.e-9);
                    for(double h:sw.heating) assert(h>=0.);
                    assert(fabs(flux-sw.ground*(1.-albedo)-sw.air-sw.reflected)<1.e-8);
                }
            }
        }
    }
    auto wet=clear;
    wet.layers[4].temperature=170.;
    wet.layers[4].gas[Vapour]=.002;
    wet.collectAir();
    const double initial=wet.gas[Vapour];
    vertical::clouds(wet,120.);
    wet.collectAir();
    const double formed=depth(wet);
    assert(formed>0. && wet.layers[4].temperature>170.);
    const auto cloudy=solve(wet,500.,.8,wet.albedo());
    for(auto& l:wet.layers) l.temperature=260.;
    vertical::clouds(wet,120.);
    wet.collectAir();
    assert(depth(wet)<formed && solve(wet,500.,.8,wet.albedo()).direct>cloudy.direct);
    assert(fabs(initial-wet.gas[Vapour]-wet.haze-wet.ice-wet.liquid)<1.e-12);
    std::printf("Cloud optics: visible tau ice %.6f liquid %.6f, SW absorbed clear/ice %.6f/%.6f, "
                "reflected %.6f/%.6f, night surface net %.6f/%.6f, TOA IR %.6f/%.6f, "
                "max closure error %.4g W/m2\n",
                snow.cloud,depth(drops),bare.absorbed,snow.absorbed,bare.reflected,snow.reflected,
                dark.surface,overcast.surface,dark.outgoing,overcast.outgoing,error);
}
} // namespace mars
