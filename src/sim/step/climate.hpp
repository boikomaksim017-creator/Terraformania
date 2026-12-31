#pragma once
#include "../diagnostics/statistics.hpp"
#include "../diagnostics/timing.hpp"
#include "../ice/glacier.hpp"
#include "../caves/cave_heat.hpp"
#include "../core/space.hpp"
#include "../atmosphere/vertical.hpp"
#include "../atmosphere/wind.hpp"
#include "../soil/pores.hpp"
#include "../water/hydrology.hpp"
#include "co2.hpp"
#include "../atmosphere/sunlight.hpp"
#include <memory>
#include <optional>
#include <algorithm>

namespace mars {
struct Budget {
    double surfaceLiquid=0.,bedLiquid=0.,caveLiquid=0.,cloudLiquid=0.,bedVapour=0.,bedIce=0.;
    double liquid() const { return surfaceLiquid+bedLiquid+caveLiquid+cloudLiquid; }
    double escaped=0.,caveIce=0.,underground=0.;
    Inventory gas{},caveGas{};
    double stock(int species) const { return gas[species]+caveGas[species]; }
    double dry=0,ice=0,soil=0,cloud=0,dryArea=0,iceArea=0;
    double cap[2]{},waterCap[2]{},area[2]{};
    double carbon() const { return stock(CO2)+dry; }
    double water() const { return stock(Vapour)+ice+soil+cloud+caveIce+underground+surfaceLiquid+caveLiquid; }
    double meanPressure() const { return Mixture(gas).pressure()/planetArea; }
};

inline double dayMean(Vec n,const Sun& sun) {
    const double s=n.z*sun.dir.z;
    const double c=sqrt(fmax(0.,(1.-n.z*n.z)*(1.-sun.dir.z*sun.dir.z)));
    if(s>=c) return s;
    if(s<=-c) return 0.;
    const double halfDay=acos(-s/c);
    return 2.*(s*halfDay+c*sin(halfDay))/tau;
}

// Integral of the penumbra over a plane normal to sunlight is the
// projected moon area. Bin that power along the moving track, not a
// full-cell eclipse at the midpoint. Neglect grazing partial footprints.
inline void eclipseLoss(double mid,double dt,double* loss) {
    const int samples=int(ceil(dt/45.));
    for(int k=0;k<samples;++k) {
        const Sun sun(mid+dt*((k+.5)/samples-.5));
        const Sky sky(sun);
        for(int i=0;i<2;++i) {
            Vec p{};
            if(!sky.footprint(i,p)) continue;
            const int j=cellIndex(p.longitude(),p.latitude());
            const double r=moons[i].meanRadius;
            loss[j]+=sun.flux*(.5*tau*r*r)/(samples*grid()[j].area);
        }
    }
}

struct Climate {
    // Bolometric forcing for reproducible experiments. The orbit, apparent
    // solar radius and wind history still use the unmodified Sun.
    double illumination=1.;
    double windPotential=0.; // J, change in gravitational energy carried over terrain
    SpaceHistory history;
    stats::Archive archive;
    std::vector<Column> cells;
    Glacier sheet;
    std::vector<CaveState> caves=std::vector<CaveState>(caveCount);
    void initCaves(const std::vector<std::array<double,2>>& legacy={});
    Climate();

    const Column& at(Vec p) const { return cells[cellIndex(p.longitude(),p.latitude())]; }
    // Diagnostic column. Start from the regional substrate and project the
    // layer inventories hydrostatically to the actual MOLA elevation.
    // Re-solve one local sol from the current regional layer inventories.
    // The panel cannot create extra mass in the global grid.
    Column local(Vec point,double seconds) const;

    Budget budget() const;

    // Sample at simulation time only. A cell can have a pending short step.
    // Energy totals are integrated over completed steps, including every
    // substep of Y. Rates use each cell's actual integration time.
    void log(double time,bool reset=false);

    // The state below lives only inside one vertical solve. The GPU gets
    // neither a Column nor access to the reservoirs being updated.
    struct SurfaceStep {
        ir::Radiation lw;
        soil::Step substrate;
        thermal::IceStep ground;
        vertical::Transport transport;
        double solarFlux,reflected,undergroundIR,heat,solarAir=0.;
        wind::Masses airMass{};
        bool separate;
        double share;
        co2::Equation phase;

        SurfaceStep(Column& c,const soil::Medium& medium,const ir::Radiation& light,
                    const Mixture& mix,double dt,double lower,double flux,double reflection,
                    double interior,double bare,double incoming,bool isolated,double area)
            :lw(light),substrate(medium,c.subsurface,dt),ground(c,substrate,dt,isolated),
             transport(c.layers,dt,c.ground,lower),solarFlux(flux),reflected(reflection),
             undergroundIR(interior),heat(medium.heat[0]),separate(isolated),share(area) {
            transport.solve(c.layers,dt,lower,c.wind.data());
            airMass=wind::masses(c);
            const double conduct=transport.surface;
            const double storage=heat/dt,film=isolated ? 0. : c.liquid*water::cp/dt;
            const double forcing=incoming+ground.source+conduct*transport.reference+storage*c.ground+film*c.poolT;
            phase={c.gas[CO2],mix.mass,mix.moles,dt,storage+ground.load+conduct+film,
                   bare*ir::emissivity,forcing};
            phase.bound(c.dry);
        }
    };
    using Pending=std::optional<SurfaceStep>;

    // Optional substep measurements for a column experiment. No state in saves.
    struct PhaseTrace { double seconds=0.,peak=0.,gone=-1.; };

    // Conservative IR sweeps and implicit surface / lower air conduction.
    static void exchange(Column& c,double solarFlux,double dt,double inertia=207.,
                         Climate* planet=nullptr,int column=0,double time=0.,PhaseTrace* trace=nullptr,
                         Pending* finalStep=nullptr,double cosZenith=1.,
                         const Sun* light=nullptr,const ir::Slabs* optical=nullptr);
    static void prepare(Pending& slot,Column& c,double solarFlux,double dt,double inertia,
                           Climate* planet,int column,double time,
                           const optics::Lighting* lighting=nullptr,const ir::Slabs* optical=nullptr);

    static double waterFactor(const Column& c,const co2::Equation& phase);
    static void pack(const Column& c,const SurfaceStep& state,co2::Input& v);

    struct Solution {
        double temperature;
        vertical::SurfaceWater water;
    };
    // Mass, pressure, enthalpy and the convergence path remain FP64.
    static Solution surface(const Column& c,const co2::Equation& q,double moved,
                            bool separate=false,double share=0.,bool* complex=nullptr);

    // Reject the whole prediction for a column before changing any stock.
    // Residuals are measured in K, kg/m² and W/m². The device never adds
    // heat directly to a reservoir or accumulates fluxes over time.
    static bool accept(const Column& c,const SurfaceStep& state,double moved,
                       const co2::Result& r,Solution& solved,double& space);

    static bool finish(Column& c,SurfaceStep& state,double moved,const co2::Result* estimate=nullptr);

    // One workspace per simulation, outside World, saves and snapshots.
    struct Hybrid {
        struct Slot {
            Pending step;
            unsigned index=0;
            bool used=false,reset=false;
        };
        struct Scratch {
            Slot slots[cellCount];
            co2::Input input[cellCount];
            co2::Result results[cellCount];
        };
        struct OpticalScratch {
            ir::OpticalInput input[cellCount];
            ir::Slabs depth[cellCount];
        };
        std::unique_ptr<OpticalScratch> optics;
        co2::Status opticalStatus=co2::Status::unavailable;
        co2::Times opticalTimes;
        unsigned opticalCount=0,opticalBytes=0;
        void prepareOptics(const std::vector<Column>& cells,uint64_t ticks);
        const ir::Slabs* opticalDepth(int i) const {
            return opticalCount && optics ? &optics->depth[i] : nullptr;
        }
        wind::Batch winds;
        co2::Backend& backend;
        std::unique_ptr<Scratch> work;
        co2::Status status;
        co2::Times times;
        unsigned active=0,accepted=0;
        uint64_t batches=0;
        explicit Hybrid(co2::Backend& device,co2::Status initial=co2::Status::ready)
            :backend(device),status(initial) {
            if(status==co2::Status::ready) {
                work.reset(new(std::nothrow) Scratch);
                if(work) winds.enable(device);
                if(!work) status=co2::Status::memory;
                else if(device.supportsOptics()) opticalStatus=co2::Status::ready;
            }
        }
        void complete(std::vector<Column>& cells);
    };

    void advance(double mid,double dt,bool grouped=false,Hybrid* hybrid=nullptr,StepTimes* timing=nullptr);
};
} // namespace mars
