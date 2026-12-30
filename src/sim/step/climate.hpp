#pragma once
#include "../diagnostics/statistics.hpp"
#include "../ice/glacier.hpp"
#include "../caves/cave_heat.hpp"
#include "../core/space.hpp"
#include "../atmosphere/vertical.hpp"
#include "../soil/pores.hpp"
#include "../water/hydrology.hpp"
#include "co2.hpp"
#include "downward.hpp"
#include "spectral.hpp"
#include "horizontal.hpp"
#include "thermal_gpu.hpp"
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

    // Horizontal pressure gradient (Pa/m) projected to the same elevation
    // before differencing. Sample before any worker changes the atmosphere.
    double gradient(int i) const;

    // The state below lives only inside one vertical solve. The GPU gets
    // neither a Column nor access to the reservoirs being updated.
    struct SurfaceStep {
        ir::Radiation lw;
        soil::Step substrate;
        thermal::IceStep ground;
        vertical::Transport transport;
        double solarFlux,reflected,undergroundIR,heat;
        bool separate;
        double share,contact;
        co2::Equation phase;

        SurfaceStep(Column& c,const soil::Medium& medium,const ir::Radiation& light,
                    const Mixture& mix,double dt,double lower,double flux,double reflection,
                    double interior,double bare,double incoming,bool isolated,double area,const thermalgpu::Result* estimate)
            :lw(light),substrate(medium,c.subsurface,dt,estimate ? estimate->soil : nullptr),
             ground(c,substrate,dt,isolated,estimate ? estimate->mantle : nullptr),
             transport(c.layers,dt,c.ground,lower,estimate ? estimate->flow : nullptr),solarFlux(flux),reflected(reflection),
             undergroundIR(interior),heat(medium.heat[0]),separate(isolated),share(area),
             contact(estimate ? estimate->water : NAN) {
            transport.solve(c.layers,dt,lower);
            const double conduct=transport.surface;
            const double storage=heat/dt,film=isolated ? 0. : c.liquid*water::cp/dt;
            const double forcing=incoming+ground.source+conduct*transport.reference+storage*c.ground+film*c.poolT;
            phase={c.gas[CO2],mix.mass,mix.moles,dt,storage+ground.load+conduct+film,
                   bare*ir::emissivity,forcing};
            phase.bound(c.dry);
        }
    };
    using Pending=std::optional<SurfaceStep>;

    struct Deferred {
        double flux=0.,seconds=0.,time=0.,gradient=0.;
    };
    // Optional substep measurements for a column experiment. No state in saves.
    struct PhaseTrace { double seconds=0.,peak=0.,gone=-1.; };

    // Conservative IR sweeps and implicit surface / lower air conduction.
    static void exchange(Column& c,double solarFlux,double dt,double inertia=207.,
                         Climate* planet=nullptr,int column=0,double time=0.,double gradientPa=0.,PhaseTrace* trace=nullptr,
                         Deferred* finalStep=nullptr);
    static void prepare(Pending& slot,Column& c,double solarFlux,double dt,double inertia,
                           Climate* planet,int column,double time,double gradientPa,
                           const ir::Radiation* light=nullptr,const soil::Medium* bed=nullptr,
                           const thermalgpu::Result* estimate=nullptr);

    static double waterFactor(const Column& c,const co2::Equation& phase);
    static void pack(const Column& c,const SurfaceStep& state,co2::Input& v,bool resident=false);

    struct Solution {
        double temperature;
        vertical::SurfaceWater water;
    };
    // Mass, pressure, enthalpy and the convergence path remain FP64.
    static Solution surface(const Column& c,const co2::Equation& q,double moved,
                            bool separate=false,double share=0.,bool* complex=nullptr,const co2::Result* seed=nullptr);

    // Reject the whole prediction for a column before changing any stock.
    // Residuals are measured in K, kg/m² and W/m². The device never adds
    // heat directly to a reservoir or accumulates fluxes over time.
    static bool accept(const Column& c,const SurfaceStep& state,double moved,
                       const co2::Result& r,Solution& solved,double& space);

    static bool finish(Column& c,SurfaceStep& state,double moved,const co2::Result* estimate=nullptr,
                       const Column* originalOptics=nullptr);

    // One workspace per simulation, outside World, saves and snapshots.
    struct Hybrid {
        const unsigned limit;
        struct Slot {
            Deferred last;
            Pending step;
            std::optional<ir::Radiation> light;
            std::optional<soil::Medium> bed;
            unsigned index=0;
            bool used=false,reset=false,trial=false,optics=false,traces=false;
        };
        struct Scratch {
            std::unique_ptr<Slot[]> slots;
            std::unique_ptr<Column[]> trial;
            std::unique_ptr<co2::Input[]> input;
            std::unique_ptr<co2::Result[]> results;
            std::unique_ptr<down::Input[]> atmosphere;
            std::unique_ptr<spectral::Input[]> composition;
            std::unique_ptr<spectral::Trace[]> trace;
            std::unique_ptr<down::Result[]> light;
            std::unique_ptr<thermalgpu::Input[]> material;
            std::unique_ptr<thermalgpu::Result[]> heat;
            std::unique_ptr<horizontal::Input[]> donor;
            std::unique_ptr<double[]> temperatures,saturation;
            size_t bytes=0;
            template<class T> void allocate(std::unique_ptr<T[]>& array,unsigned n) {
                array.reset(new T[n]);
                bytes+=n*sizeof(T);
            }
            Scratch(unsigned n,const co2::Backend& device) {
                allocate(slots,n);
                allocate(trial,n);
                allocate(input,n);
                allocate(results,n);
                if(device.spectraOnDevice()) {
                    allocate(composition,n);
                    allocate(trace,n);
                } else allocate(atmosphere,n);
                allocate(light,n);
                allocate(material,n);
                allocate(heat,n);
                allocate(donor,n);
                if(device.saturationOnDevice()) {
                    allocate(temperatures,n*layerCount);
                    allocate(saturation,n*layerCount);
                }
            }
        };
        std::unique_ptr<horizontal::Result[]> winds;
        co2::Backend& backend;
        std::unique_ptr<Scratch> work;
        co2::Status status;
        co2::Times times;
        unsigned active=0,accepted=0;
        uint64_t batches=0;
        explicit Hybrid(co2::Backend& device,co2::Status initial=co2::Status::ready)
            :limit(std::min(unsigned(cellCount),device.capacity())),backend(device),status(initial) {
            if(status==co2::Status::ready) {
                if(!limit || (device.spectraOnDevice() && !(device.pipeline() && device.resident()))) {
                    status=co2::Status::invalid;
                    return;
                }
                try { work=std::make_unique<Scratch>(limit,device); }
                catch(const std::bad_alloc&) { status=co2::Status::memory; }
            }
        }
        void complete(Climate& planet,unsigned base,unsigned size);
        bool transport(const std::vector<Column>& cells,double rate,double* weights);
    };

    void advance(double mid,double dt,bool average=false,Hybrid* hybrid=nullptr);
};
} // namespace mars
