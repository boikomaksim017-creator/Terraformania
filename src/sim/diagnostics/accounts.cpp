#include "../step/climate.hpp"
#ifdef _MSC_VER
#include <execution>
#endif

namespace mars {
// Keep planetary sums in cell order both for a standalone budget and
// for the history sample. The latter reads each column's ledger alongside
// its inventory, avoiding a separate pass over the whole planet.
static void addColumn(Budget& b,const Column& c,const Site& s) {
    const int pole=s.normal.z>0 ? 0 : 1;
    const double a=s.area;
    for(int j=0;j<gasCount;++j) b.gas[j]+=a*c.gas[j];
    b.dry+=a*c.dry;
    const double frozen=c.ice+c.sheetMass();
    b.ice+=a*frozen;
    b.soil+=a*c.bound;
    b.underground+=a*c.strata.water();
    b.surfaceLiquid+=a*c.liquid;
    for(const auto& bed:c.strata.bed) {
        b.bedLiquid+=a*bed.liquid;
        b.bedIce+=a*bed.ice();
        b.bedVapour+=a*bed.vapour;
    }
    b.cloud+=a*c.haze;
    for(const auto& l:c.layers) b.cloudLiquid+=a*l.drops;
    if(c.dry>=1.) b.dryArea+=a;
    const double covered=c.ice>=1. ? 1. : (c.sheetMass()>0 ? c.fraction : 0.);
    b.iceArea+=a*covered;
    if(fabs(s.normal.z)>=.70710678) {
        b.cap[pole]+=a*c.dry;
        b.waterCap[pole]+=a*frozen;
        b.area[pole]+=a*(c.dry>=1. ? 1. : covered);
    }
}

static void addCaves(Budget& b,const std::vector<CaveState>& caves) {
    for(const auto& state:caves) {
        b.caveIce+=state.ice(); b.caveLiquid+=state.liquid();
        for(const auto& z:state.zone) for(int j=0;j<gasCount;++j) b.caveGas[j]+=z.air.gas[j];
    }
}

Budget Climate::budget() const {
    Budget b;
    b.escaped=history.escaped;
    const auto& sites=grid();
    for(int i=0;i<cellCount;++i) addColumn(b,cells[i],sites[i]);
    addCaves(b,caves);
    return b;
}

void Climate::log(double time,bool reset) {
    using namespace stats;
    if(reset) archive={};
    const Sun sun(time);
    Point p{};
    p[Time]=time;
    p[Coldest]=INFINITY; p[Hottest]=-INFINITY;
    p[Distance]=227940000.*sqrt(590./sun.flux);
    p[Flux]=sun.flux*illumination;
    Budget b;
    b.escaped=history.escaped;
    const auto& sites=grid();
    double u=windPotential,input=0.;
#if defined(_MSC_VER) || defined(_OPENMP)
    // Independent heat inventories are expensive (layers, rocks, pores).
    // Evaluate in parallel, then accumulate in fixed geographical order.
    struct Heat { double total,blocks; };
    std::array<Heat,cellCount> heat;
    auto inventory=[&](const Column& c) {
        auto& h=heat[&c-cells.data()];
        h.total=stats::energy(c,&h.blocks);
    };
#ifdef _MSC_VER
    std::for_each(std::execution::par,cells.cbegin(),cells.cend(),inventory);
#else
#pragma omp parallel for schedule(static)
    for(int i=0;i<cellCount;++i) inventory(cells[i]);
#endif
#endif
    for(int i=0;i<cellCount;++i) {
        const auto& g=sites[i];
        auto& c=cells[i];
        addColumn(b,c,g);
        auto& m=c.meter;
        const double a=g.area;
        const double skin=c.skinT();
        p[Ground]+=a*skin/planetArea;
        p[Air]+=a*c.air/planetArea;
        p[Coldest]=fmin(p[Coldest],skin); p[Hottest]=fmax(p[Hottest],skin);
#if defined(_MSC_VER) || defined(_OPENMP)
        u+=a*heat[i].total;
        p[BodyHeat]+=a*heat[i].blocks;
#else
        double blocks;
        u+=a*stats::energy(c,&blocks);
        p[BodyHeat]+=a*blocks;
#endif
        if(reset) {
            m={};
            const double light=a*illumination*sun.flux*fmax(0.,sun.dir.dot(g.normal));
            const double actual=light*Sky(sun).transmission(g.normal);
            p[Sunlight]+=actual; p[Shadow]+=light-actual;
            const auto view=optics::diagnose(c,actual/a,fmax(0.,sun.dir.dot(g.normal)));
            p[Reflected]+=a*view.reflected;
            p[InAir]+=actual-a*(view.reflected+view.absorbed);
            p[Infrared]+=a*view.outgoing;
        } else if(m.seconds>0.) {
            const double rate=a/m.seconds;
            p[Sunlight]+=rate*m.solar; p[Shadow]+=rate*m.occulted;
            p[InAir]+=rate*m.solarAir;
            p[Reflected]+=rate*m.reflected; p[Infrared]+=rate*m.outgoing;
            p[Condense]+=rate*m.deposit; p[Sublime]+=rate*m.sublime;
            p[DryIn]+=rate*m.dryIn; p[DryOut]+=rate*m.dryOut;
            p[LostHeat]+=rate*m.escape;
            p[Latent]+=a*m.latent;
            input+=a*(m.solar-m.reflected-m.outgoing+m.seconds*soil::geothermal-m.escape);
            m={};
        }
    }
    addCaves(b,caves);
    const Mixture mix(b.gas);
    p[Pressure]=b.meanPressure(); p[Mass]=mix.mass;
    p[Water]=b.water(); p[Carbon]=b.carbon();
    p[Liquid]=b.liquid(); p[SurfaceLiquid]=b.surfaceLiquid; p[BedLiquid]=b.bedLiquid;
    p[CaveLiquid]=b.caveLiquid; p[CloudLiquid]=b.cloudLiquid;
    p[GroundIce]=b.bedIce; p[GroundVapour]=b.bedVapour;
    p[Cloud]=b.cloud-b.cloudLiquid; p[Steam]=b.gas[mars::Vapour]+b.caveGas[mars::Vapour];
    p[Escape]=b.escaped; p[Bound]=b.soil; p[Frozen]=b.ice;
    p[Buried]=b.underground; p[Caves]=b.caveIce;
    p[NorthIce]=b.waterCap[0]; p[SouthIce]=b.waterCap[1];
    p[NorthDry]=b.cap[0]; p[SouthDry]=b.cap[1];
    p[NorthArea]=b.area[0]*1.e-6; p[SouthArea]=b.area[1]*1.e-6;
    p[IceArea]=b.iceArea*1.e-6;
    p[Ocean]=b.water()/(planetArea*1000.);
    for(int i=0;i<gasCount;++i) {
        p[GasStart+i]=b.gas[i];
        p[GasStart+gasCount+i]=100.*mix.fraction(b.gas[i],Gas(i));
        p[GasStart+2*gasCount+i]=p[GasStart+gasCount+i]*p[Pressure]/100.;
    }
    for(int id=0;id<caveCount;++id) {
        const auto& plan=cave::plans()[id];
        for(int j=0;j<cave::rooms;++j) {
            const auto& z=caves[id].zone[j];
            const auto& parts=plan.room[j].part;
            const double blocks=z.stones.energy(.08*parts[cave::Floor].area,thermal::debris);
            p[BodyHeat]+=blocks;
            u+=blocks+z.air.heat()+latentH2O*z.air.gas[mars::Vapour]+latentCO2*z.air.gas[CO2];
            u+=z.rockHeat(plan.room[j]);
            if(z.test.installed) {
                const double body=z.test.plate.energy(z.test.body);
                p[BodyHeat]+=body;
                u+=body+z.test.remaining;
            }
        }
    }
    p[Ground]-=273.15; p[Air]-=273.15; p[Coldest]-=273.15; p[Hottest]-=273.15;
    p[Albedo]=100.*p[Reflected]/p[Sunlight];
    p[Absorbed]=p[Sunlight]-p[Reflected];
    p[OnLand]=p[Absorbed]-p[InAir];
    p[Net]=(p[Absorbed]-p[Infrared])/planetArea;
    p[Geo]=soil::geothermal*planetArea;
    p[Greenhouse]=p[Ground]+273.15-sqrt(sqrt(p[Infrared]/(planetArea*ir::sigma)));
    if(reset) archive.origin=u;
    archive.integral+=input;
    p[Stored]=u-archive.origin;
    p[Residual]=p[Stored]-archive.integral;
    if(!reset) {
        const auto& r=archive.recent;
        const auto& last=r.last();
        p[EscapeRate]=(p[Escape]-last[Escape])/(time-last[Time]);
        // Signed phase heat over the available part of the last sol.
        // Weight the first intersected interval by its overlap.
        p[LatentSol]=p[Latent];
        const double start=time-solSeconds;
        for(size_t j=r.values.size()-1;j && r.at(j)[Time]>start;--j) {
            const auto& v=r.at(j);
            const double t0=r.at(j-1)[Time];
            p[LatentSol]+=v[Latent]*(v[Time]-std::max(start,t0))/(v[Time]-t0);
        }
    }
    archive.add(p);
}

} // namespace mars
