#pragma once
#include "../src/sim/core/world.hpp"
#include <cassert>
#include <cstdio>

namespace mars {
inline void checkPhaseGuard(const World& world) {
    auto sample=[&](double t,double pressure,double ice,double dry) {
        auto c=world.climate.at(radial(267.*deg,1.*deg));
        c.gas={}; c.gas[dry>0. ? CO2 : N2]=pressure/gravity;
        c.air=c.nearAir=c.ground=c.boundT=c.core=c.poolT=t;
        c.subsurface.t.fill(t);
        c.frost.water.t.fill(t); c.frost.co2.t.fill(t);
        c.bulk=c.loss=c.bound=c.haze=c.fraction=c.liquid=0.;
        c.ice=ice; c.dry=dry;
        c.stratify();
        c.stones.seed(t); c.meter={};
        for(auto& b:c.strata.bed) b.pore=b.vapour=b.lens=b.liquid=0.;
        return c;
    };
    auto waterKg=[](const Column& c) {
        return c.gas[Vapour]+c.haze+c.ice+c.liquid+c.sheetMass()+c.bound+c.strata.water();
    };
    // A cold layer can sublime without a transition or any retries.
    auto cold=sample(210.,907.,1.,0.);
    Climate::PhaseTrace quiet;
    Climate::exchange(cold,250.,600.,207.,nullptr,0,0.,&quiet);
    assert(cold.ice>0. && cold.ice<1. && quiet.trials==0 && quiet.retries==0);

    // Cooling a bare surface through saturation must also be detected.
    auto night=sample(240.,907.,0.,0.);
    night.layers[0].gas[Vapour]=.005;
    night.collectAir();
    Climate::PhaseTrace dew;
    Climate::exchange(night,0.,600.,207.,nullptr,0,0.,&dew);
    assert(dew.trials>0 && night.ice>0. && fabs(waterKg(night)-.005)<1.e-10);
    auto winter=sample(148.,610.,0.,1.);
    winter.dry=0.;
    Climate::PhaseTrace cap;
    Climate::exchange(winter,0.,600.,207.,nullptr,0,0.,&cap);
    assert(cap.trials>0 && winter.dry>0. && fabs(winter.dry+winter.gas[CO2]-610./gravity)<1.e-10);

    for(bool carbon:{false,true}) {
        const auto initial=carbon ? sample(148.,610.,0.,.1) : sample(270.,907.,.1,0.);
        const double flux=carbon ? 500. : 1000.;
        Column c=initial,fine=initial,batched=initial;
        Climate::PhaseTrace trace,reference;
        Climate::exchange(c,flux,600.,207.,nullptr,0,0.,&trace);
        for(int i=0;i<100;++i) Climate::exchange(fine,flux,6.,207.,nullptr,0,0.,&reference);
        assert(trace.trials>=trace.retries && trace.retries>0 && reference.trials==0);
        assert(c.valid() && fine.valid() && trace.seconds==600. && c.meter.seconds==600.);
        assert(fabs(c.meter.solar-600.*flux)<1.e-7);
        assert(fabs(waterKg(c)-waterKg(initial))<1.e-10);
        assert(fabs(c.gas[CO2]+c.dry-initial.gas[CO2]-initial.dry)<1.e-10);
        const auto& m=c.meter;
        const double residual=stats::energy(c)-stats::energy(initial)-m.solar+
                              m.outgoing+m.reflected-m.seconds*soil::geothermal;
        assert(fabs(residual)<.01);
        if(carbon) {
            assert(c.dry==0. && fine.dry==0. && fabs(c.ground-fine.ground)<2.);
            assert(fabs(m.dryOut-initial.dry)<1.e-10);
        } else {
            assert(c.ice==0. && c.liquid>0. && c.liquid<trace.peak);
            assert(trace.gone>0. && fabs(trace.gone-reference.gone)<=6.);
            assert(fabs(trace.peak-reference.peak)<.001);
            assert(fabs(c.gas[Vapour]-fine.gas[Vapour])<.001);
        }
        // The hybrid path defers only the accepted final interval.
        // Completing it on CPU after device failure must not replay a trial.
        Climate::Pending last;
        Climate::exchange(batched,flux,600.,207.,nullptr,0,0.,nullptr,&last);
        assert(last && batched.meter.seconds>0. && batched.meter.seconds<600.);
        Climate::finish(batched,*last,last->phase.solve());
        assert(batched.gas==c.gas && batched.ground==c.ground && batched.dry==c.dry &&
               batched.ice==c.ice && batched.liquid==c.liquid && batched.meter.seconds==m.seconds &&
               batched.meter.solar==m.solar && batched.meter.latent==m.latent);
        std::printf("Phase %s: %u trials, %u retries, %.4g J/m2 residual, ",
                    carbon ? "CO2" : "H2O",trace.trials,trace.retries,residual);
        if(carbon) std::printf("ground %.3f / %.3f K\n",c.ground,fine.ground);
        else std::printf("ice gone %.3f / %.3f s\n",trace.gone,reference.gone);
    }
}
} // namespace mars
