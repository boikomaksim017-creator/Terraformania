#pragma once
#include "statistics.hpp"
#include "glacier.hpp"
#include "cave_heat.hpp"
#include "space.hpp"
#include "vertical.hpp"
#include "pores.hpp"
#include "hydrology.hpp"
#include <algorithm>
#ifdef _MSC_VER
#include <execution>
#endif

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
    void initCaves(const std::vector<std::array<double,2>>& legacy={}) {
        for(int i=0;i<cellCount;++i)
            for(int id:caveCells()[i]) {
                caves[id]={};
                const auto old=legacy.empty() ? std::array<double,2>{} : legacy[id];
                caves[id].fill(cave::plans()[id],cells[i],grid()[i],old[0],old[1]*caverns()[id].walls());
            }
    }
    Climate():cells(cellCount) {
        sheet.collect(cells);
        const auto& sites=grid();
        double total=0;
        for(const auto& item:gases) total+=item.molar*item.initial;
        for(int i=0;i<cellCount;++i) {
            const auto& s=sites[i];
            Column& c=cells[i];
            const double lat=s.normal.latitude()/deg;
            for(int j=0;j<gasCount;++j)
                c.gas[j]=625./gravity*s.weight*gases[j].initial*gases[j].molar/total;
            // Initial deposits at northern spring equinox, never applied again.
            const double plateau=(s.elevation*.001+(lat>0 ? 3.75 : -3.25));
            const double polar=smooth((fabs(lat)-77.)/5.)*smooth(.54+plateau*1.35);
            // Annual radiative equilibrium as a seed. Sample equal time
            // intervals of the orbit, without an altitude temperature offset.
            double incoming=0.;
            for(int month=0;month<24;++month) {
                const Sun season((month+.5)*year/24.);
                incoming+=season.flux*dayMean(s.normal,season)/24.;
            }
            c.dry=420.*smooth((lat-58.+plateau*.3)/21.)+4000.*polar*smooth((-lat-84.)/5.);
            c.bound=.043+.32*smooth((fabs(lat)-31.)/39.);
            c.ground=pow(incoming*(1.-c.albedo())/(ir::emissivity*ir::sigma),.25);
            c.core=c.ground;
            if(c.dry>0) c.ground=dryPoint(Mixture(c.gas).partial(c.gas[CO2],CO2));
            c.air=c.ground;
            c.nearAir=c.air;
            // A cold start partitions initial water between air and surface.
            auto mixture=Mixture(c.gas);
            double cold=fmin(c.air,c.ground);
            double excess=fmax(0.,c.gas[Vapour]-saturationPa(cold)*gases[Vapour].molar/(gravity*mixture.molar()));
            c.gas[Vapour]-=excess;
            c.ice+=excess;
            soil::initialise(c,s);
            thermal::initIce(c);
            c.medium(s.inertia).seed(c.subsurface,c.core,c.core);
            c.stratify();
            c.observe(c.nearAir,true);
        }
        initCaves();
        log(0.,true);
    }

    const Column& at(Vec p) const { return cells[cellIndex(p.longitude(),p.latitude())]; }
    // Diagnostic column. Start from the regional substrate and project the
    // layer inventories hydrostatically to the actual MOLA elevation.
    // Re-solve one local sol from the current regional layer inventories.
    // The panel cannot create extra mass in the global grid.
    Column local(Vec point,double seconds) const {
        const double lon=point.longitude(),lat=point.latitude();
        const int index=cellIndex(lon,lat);
        const Site& cell=grid()[index];
        Column c=cells[index];
        const Mixture mix(c.gas);
        const double dz=atlas.elevation(lon,lat)-cell.elevation;
        const double ratio=exp(-gravity*dz*mix.molar()/(gasConstant*c.air));
        for(auto& l:c.layers) for(double& gas:l.gas) gas*=ratio;
        c.collectAir();
        c.pending=c.sunlight=0.;
        const double ti=atlas.thermalInertia(lon,lat);
        const double mantle=polarSample(sheet.h,point)*(c.bulk>0. ? c.sheetMass()/c.bulk : 0.);
        c.bulk=mantle*densityIce;
        c.loss=0.;
        c.fraction=mantle>0. ? 1. : 0.;
        if(seconds<=0.) return c;
        const double duration=fmin(seconds,solSeconds);
        c.ground=c.dry>0. ? dryPoint(Mixture(c.gas).partial(c.gas[CO2],CO2)) : c.subsurface.at(soil::tenCm);
        c.observe(surfaceAir(c,Mixture(c.gas)),true);
        const double initialTime=seconds-duration;
        const int steps=int(ceil(duration/(solSeconds/96.)));
        const double dt=steps ? duration/steps : 0.;
        double hour=Sun(initialTime).hour(lon);
        for(int i=0;i<steps;++i) {
            const Sun sun(initialTime+(i+.5)*dt);
            const double cosZenith=fmax(0.,point.dot(sun.dir));
            const double light=illumination*cosZenith*sun.flux*Sky(sun).transmission(point);
            exchange(c,light,dt,ti>0. ? ti : cell.inertia);
            double nextHour=Sun(initialTime+(i+1)*dt).hour(lon);
            c.observe(surfaceAir(c,Mixture(c.gas)),nextHour<hour);
            hour=nextHour;
        }
        return c;
    }

    Budget budget() const {
        Budget b;
        b.escaped=history.escaped;
        const auto& sites=grid();
        for(int i=0;i<cellCount;++i) {
            const auto& c=cells[i];
            const auto& s=sites[i];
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
        for(const auto& state:caves) {
            b.caveIce+=state.ice(); b.caveLiquid+=state.liquid();
            for(const auto& z:state.zone) for(int j=0;j<gasCount;++j) b.caveGas[j]+=z.air.gas[j];
        }
        return b;
    }

    // Sample at simulation time only. A cell can have a pending short step.
    // Energy totals are integrated over completed steps, including every
    // substep of Y. Rates use each cell's actual integration time.
    void log(double time,bool reset=false) {
        using namespace stats;
        if(reset) archive={};
        const Sun sun(time);
        Point p{};
        p[Time]=time;
        p[Coldest]=INFINITY; p[Hottest]=-INFINITY;
        p[Distance]=227940000.*sqrt(590./sun.flux);
        p[Flux]=sun.flux*illumination;
        const auto b=budget();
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
        double u=0.,input=0.;
        for(int i=0;i<cellCount;++i) {
            const auto& g=grid()[i];
            auto& c=cells[i];
            auto& m=c.meter;
            const double a=g.area;
            p[Ground]+=a*c.skinT()/planetArea;
            p[Air]+=a*c.air/planetArea;
            p[Coldest]=fmin(p[Coldest],c.skinT()); p[Hottest]=fmax(p[Hottest],c.skinT());
            double blocks;
            u+=a*stats::energy(c,&blocks);
            p[BodyHeat]+=a*blocks;
            if(reset) {
                m={};
                const double light=a*illumination*sun.flux*fmax(0.,sun.dir.dot(g.normal));
                const double actual=light*Sky(sun).transmission(g.normal);
                p[Sunlight]+=actual; p[Shadow]+=light-actual;
                p[Reflected]+=.93*actual*c.albedo();
                p[Infrared]+=a*ir::transfer(c,Mixture(c.gas)).space;
            } else if(m.seconds>0.) {
                const double rate=a/m.seconds;
                p[Sunlight]+=rate*m.solar; p[Shadow]+=rate*m.occulted;
                p[Reflected]+=rate*m.reflected; p[Infrared]+=rate*m.outgoing;
                p[Condense]+=rate*m.deposit; p[Sublime]+=rate*m.sublime;
                p[DryIn]+=rate*m.dryIn; p[DryOut]+=rate*m.dryOut;
                p[LostHeat]+=rate*m.escape;
                p[Latent]+=a*m.latent;
                input+=a*(m.solar-m.reflected-m.outgoing+m.seconds*soil::geothermal-m.escape);
                m={};
            }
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
        p[InAir]=.07*p[Sunlight];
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

    // Horizontal pressure gradient (Pa/m) projected to the same elevation
    // before differencing. Sample before any worker changes the atmosphere.
    double gradient(int i) const {
        const int row=i/gridW,x=i%gridW;
        const double spacing=length/gridW;
        auto atHeight=[&](int k) {
            return cave::sitePressure(cells[k],grid()[i].elevation-grid()[k].elevation);
        };
        const double east=(atHeight(row*gridW+(x+1)%gridW)-atHeight(row*gridW+(x+gridW-1)%gridW))/
                          (2.*spacing*cos(grid()[i].normal.latitude()));
        const int a=row?i-gridW:i,b=row<gridH-1?i+gridW:i;
        return hypot(east,(atHeight(a)-atHeight(b))/(spacing*((b-a)/gridW)));
    }

    // Optional substep measurements for a column experiment. No state in saves.
    struct PhaseTrace { double seconds=0.,peak=0.,gone=-1.; };

    // Conservative IR sweeps and implicit surface / lower air conduction.
    static void exchange(Column& c,double solarFlux,double dt,double inertia=207.,
                         Climate* planet=nullptr,int column=0,double time=0.,double gradientPa=0.,PhaseTrace* trace=nullptr) {
        double elapsed=0.;
        while(elapsed<dt) {
            const double left=dt-elapsed;
            double step=left;
            const double ice=c.ice+c.sheetMass(),t=c.skinT();
            // Estimate proximity to an event from available surface power.
            // Shorten the actual coupled step, retaining elapsed time,
            // incident energy and the same horizontal world clock.
            if(left>(c.liquid>0. ? 6. : 120.) && (ice>0. || c.liquid>0.)) {
                const double power=.93*solarFlux*(1.-c.albedo())-ir::emissivity*ir::flux(t);
                const double stored=ice*water::fusion+c.liquid*(latentH2O-water::fusion);
                const double depth=sqrt(2.4*left/(densityIce*soil::waterCp));
                // Frost shares its surface heat capacity with the rock.
                // Exposed perennial ice has its own thermal boundary.
                const double rock=c.strata.bed[0].capacity()*soil::dz(0)/soil::width(0);
                const double shared=c.sheetMass()>0. && c.dry==0. ? 0. : rock;
                const double active=shared+soil::waterCp*std::min(ice,densityIce*depth)+water::cp*c.liquid;
                const double headroom=active*(water::melt(Mixture(c.gas).pressure())-t);
                const double accuracy=.1*rock;
                if(c.liquid>0. || (power>0. && power*left>=headroom && stored>accuracy)) {
                    const double crossing=power>0. ? headroom/power : left;
                    const double spent=power!=0. ? stored/fabs(power) : left;
                    const double limit=c.liquid>0. ? (c.sheetMass()>0. ? 60. : 6.) : 900.;
                    // Exhaustion follows warming. A short sublimation time
                    // alone does not force tiny steps long before the transition.
                    const double event=crossing>0. ? crossing : spent;
                    const double resolution=c.liquid>0. ? 6. : 120.;
                    step=std::min(left,std::max(resolution,std::min(limit,event)));
                }
            }
            stepColumn(c,solarFlux,step,inertia,planet,column,time+elapsed+.5*(step-dt),gradientPa);
            elapsed+=step;
            if(trace) {
                trace->seconds+=step;
                trace->peak=std::max(trace->peak,c.liquid);
                if(ice>0. && c.waterDepth()==0. && trace->gone<0.) trace->gone=trace->seconds;
            }
        }
    }
    static void stepColumn(Column& c,double solarFlux,double dt,double inertia,
                           Climate* planet,int column,double time,double gradientPa) {
        Mixture mix(c.gas);
        ir::Radiation lw(c,mix);
        lw.downward(c,dt);
        constexpr double absorption=.07;
        for(int j=0;j<layerCount;++j) {
            auto& l=c.layers[j];
            l.temperature+=dt*(lw.heating[j]+absorption*solarFlux*sigmaGrid.part[j])/l.capacity();
        }
        const auto rocks=c.footprint();
        const double shortwave=solarFlux*(1.-absorption);
        const double reflected=shortwave*c.albedo(rocks);
        const double solar=shortwave-reflected;
        const double absorbed=solar-soil::drive(c,solar,dt);
        double incoming=absorbed+lw.toGround();
        const auto medium=c.medium(inertia);
        double openings=rocks.area,undergroundIR=0.,redirected=0.;
        if(planet && !caveCells()[column].empty()) {
            const auto& cell=grid()[column];
            const Sun sun(time);
            const Sky sky(sun);

            for(int id:caveCells()[column]) {
                const auto& geom=caverns()[id];
                const auto& plan=cave::plans()[id];
                cave::Outside env(c,cell,plan.elevation,gradientPa,2.*geom.mouth);
                cave::LightBudget beam(plan,geom,sun,sky,solarFlux>0. ? planet->illumination*absorbed/solarFlux : 0.);
                // The illuminated portion of this cell cannot supply more
                // than the absorbed shortwave energy still unallocated.
                const double available=std::max(0.,(absorbed-shortwave*rocks.absorptance)*cell.area-redirected);
                if(beam.power>available) {
                    for(auto& q:beam.watts) q*=available/beam.power;
                    beam.power=available;
                }
                openings+=plan.mouth/cell.area;
                redirected+=beam.power;
                undergroundIR+=planet->caves[id].exchange(plan,c,env,beam,lw.toGround(),dt,medium)/cell.area;
                env.commit(c);
            }
            redirected/=cell.area;
            mix=Mixture(c.gas);
        }

        auto& base=c.layers.front();
        const double lower=.56*sqrt(mix.pressure()/610.);
        undergroundIR+=soil::stones(c,medium,shortwave,lw.down,lower,dt);
        // The CO2 mantle is continuous. Once it is gone, expose separate
        // water-ice and rock boundaries to radiation and gas exchange.
        const bool separate=c.sheetMass()>0. && c.fraction>0. && c.dry==0.;
        const double share=separate ? c.meltArea() : 0.;
        const double patch=share*(1.-openings);
        const double bare=(1.-openings)-patch;
        const double light=std::max(0.,absorbed-redirected-shortwave*rocks.absorptance);
        const double iceLight=light*(.49*share)/(.49*share+.78*(1.-share));
        if(separate)
            undergroundIR+=hydro::glacier(c,patch,iceLight+patch*lw.toGround(),lower,medium.heat[0],dt);
        incoming=bare*lw.toGround()+light-iceLight;
        const soil::Step substrate(medium,c.subsurface,dt);
        const thermal::IceStep ground(c,substrate,dt,separate);
        vertical::Transport transport(c.layers,dt,c.ground,lower*(1.-share));
        transport.solve(c.layers,dt,lower*(1.-share));
        const Mixture low(base.gas);
        const double conduct=transport.surface;
        const double g=c.ground;
        const double radiating=bare*ir::emissivity;
        const double storage=medium.heat[0]/dt,film=separate?0.:c.liquid*water::cp/dt;
        const double forcing=incoming+ground.source+conduct*transport.reference+storage*g+film*c.poolT;
        const double linear=storage+ground.load+conduct+film;
        // Surface energy residual and derivative in J/m² and J/(m² K).
        auto cost=[&](double t) { return dt*(linear*t+radiating*ir::flux(t)-forcing); };
        auto derivative=[&](double t) { return dt*(linear+4.*radiating*ir::sigma*t*t*t); };
        auto solve=[&](double t,double latent) {
            for(int j=0;j<16;++j) {
                const double change=(cost(t)-latent)/derivative(t);
                t-=change;
                if(fabs(change)<1.e-9) break;
            }
            return t;
        };

        // Surface CO2 equilibrium. Downward replenishment during long
        // steps is limited by the actual mass in the overlying volumes.
        auto co2Pressure=[&](double mass) {
            const double n=(c.gas[CO2]-mass)/gases[CO2].molar;
            const double all=mix.moles-mass/gases[CO2].molar;
            return all>0. ? gravity*(mix.mass-mass)*n/all : 0.;
        };
        const double freeze=dryPoint(co2Pressure(0.));
        double moved=fmax(-c.dry,cost(freeze)/latentCO2);
        if(moved>0. || (moved<0. && -moved<c.dry)) {
            double lo=moved>0. ? 0. : moved,hi=moved>0. ? fmin(c.gas[CO2],moved) : 0.;
            for(int i=0;i<22;++i) {
                const double amount=.5*(lo+hi);
                if(cost(dryPoint(co2Pressure(amount)))>amount*latentCO2) lo=amount;
                else hi=amount;
            }
            moved=.5*(lo+hi);
        }
        double next=solve(g,moved*latentCO2);
        const double effective=derivative(next);

        // Surface water only contacts the lowest volume.
        const double factor=low.moles*gases[Vapour].molar/mix.pressure();
        // Cold frost uses the low-cost implicit adsorption solve. The
        // exposed glacier and active melt use a finite enthalpy solve.
        const double pressure=mix.pressure()-gravity*moved;
        const bool phases=separate || c.liquid>0. ||
            (c.ice>0. && (next>=water::melt(pressure) || saturationPa(next)>=pressure));
        const auto waterFlux=phases ? vertical::SurfaceWater{0.,
            vertical::adsorb(c.bound,base.gas[Vapour],factor*saturationPa(next),1.-(1.-share)*(1.-c.dryCover()),dt)}
            : vertical::surfaceWater(c,base.gas[Vapour],factor,next,effective,dt);
        const double eroded=fmax(0.,-waterFlux.frost-c.ice);
        const double oldDry=c.dry/densityCO2,oldWater=c.waterDepth();
        const double latent=moved*latentCO2+waterFlux.total()*latentH2O;
        next=solve(next,latent);
        substrate.finish(c.subsurface,ground.finish(c,next));
        transport.finish(c.layers,next);
        const auto downHeat=lw.heating;
        lw.upward(c,undergroundIR+radiating*ir::flux(next),dt);
        for(int j=0;j<layerCount;++j) {
            auto& l=c.layers[j];
            l.temperature+=dt*(lw.heating[j]-downHeat[j])/l.capacity();
        }
        c.ground=next;
        if(!separate) c.poolT=next;
        c.core+=(next-c.core)*dt/(dt+50.*year);
        c.loss=fmin(c.bulk,c.loss+eroded);
        c.ice=fmax(0.,c.ice+waterFlux.frost);
        c.bound+=waterFlux.bound;
        const double oldAir=base.temperature;
        if(waterFlux.bound>0.) c.boundT+=(oldAir-c.boundT)*waterFlux.bound/c.bound;
        base.gas[Vapour]-=waterFlux.total();
        if(waterFlux.bound<0.) base.temperature+=soil::waterCp*waterFlux.bound*(oldAir-c.boundT)/base.capacity();
        if(c.bound>0.) soil::Reservoir{c.boundT,c.bound*soil::waterCp}.exchange({c.ground,medium.heat[0]},1.,dt);
        const double lost=c.frost.water.resize(oldWater,c.waterDepth(),oldAir);
        if(waterFlux.frost<0.) base.temperature+=soil::waterCp*
            (lost*densityIce+waterFlux.frost*oldAir)/base.capacity();
        c.dry+=moved;
        double dryT=0.;
        if(moved>0.) {
            double rest=moved;
            for(auto& l:c.layers) {
                const double amount=fmin(rest,l.gas[CO2]);
                dryT+=amount*l.temperature;
                l.gas[CO2]-=amount;
                rest-=amount;
                if(rest<=0.) break;
            }
            dryT/=moved;
        }
        const double removed=c.frost.co2.resize(oldDry,c.dry/densityCO2,moved>0. ? dryT : oldAir);
        if(moved<0.) {
            base.gas[CO2]-=moved;
            base.temperature+=gases[CO2].cp*(removed*densityCO2+moved*base.temperature)/base.capacity();
        }
        auto& ledger=c.meter;
        ledger.seconds+=dt;
        ledger.solar+=dt*solarFlux;
        ledger.reflected+=dt*reflected;
        ledger.outgoing+=dt*lw.space;
        ledger.latent+=latent;
        ledger.deposit+=fmax(0.,waterFlux.frost);
        ledger.sublime+=fmax(0.,-waterFlux.frost);
        ledger.dryIn+=fmax(0.,moved);
        ledger.dryOut+=fmax(0.,-moved);
        c.gas[CO2]-=moved;
        c.gas[Vapour]-=waterFlux.total();
        if(phases || (c.ice>0. && (c.ground>=water::melt(pressure) ||
            *std::max_element(c.frost.water.t.begin(),c.frost.water.t.end())>=water::melt(pressure))))
            hydro::surface(c,dt,medium.heat[0],separate);
        soil::diffuse(c,Mixture(c.gas).pressure(),dt);
        vertical::remap(c.layers);
        vertical::clouds(c,dt);
        vertical::equilibrate(c);
    }
    void advance(double mid,double dt,bool average=false) {
        const auto& sites=grid();
        const Sun sun(mid);
        double loss[cellCount]{};
        if(!average) eclipseLoss(mid,dt,loss);
        history.impacts=Impact::countAt(uint64_t(round((mid+dt*.5)/6.)));
        // Reset each longitude's measured extrema when its local sol starts.
        bool midnight[gridW]{};
        const double before=Sun(mid-dt*.5).dir.longitude();
        const double after=Sun(mid+dt*.5).dir.longitude();
        for(int x=0;x<gridW;++x) {
            const double noon=(x+.5)*tau/gridW+tau*.5;
            midnight[x]=positive(noon-after)<positive(noon-before);
        }
        const uint64_t firstTick=uint64_t(round((mid-.5*dt)/6.));
        const uint64_t lastTick=firstTick+uint64_t(round(dt/6.));
        double daily[gridH]{};
        if(average) for(int y=0;y<gridH;++y) daily[y]=dayMean(sites[y*gridW].normal,sun);
        // Accumulate exact incident energy at 6 s resolution. Integrate
        // short steps in staggered 120 s windows. Close at local midnight.
        double slopes[cellCount]{};
        for(int i:caveColumns()) {
            const uint64_t offset=(i*37+i/gridW)%20;
            if(midnight[i%gridW] || (firstTick+offset)/20!=(lastTick+offset)/20) slopes[i]=gradient(i);
        }
        // The saturation curve and shaft illumination are nonlinear.
        // On long jumps resolve day/night together in each connected
        // exterior column and its caves. Keep horizontal exchange on
        // the common world clock, with no second visit to these cells.
        std::vector<Sun> localSuns;
        const double begin=mid-.5*dt;
        const int parts=average ? int(ceil(dt/3600.)) : 1;
        const double interval=dt/parts;
        if(average) {
            localSuns.reserve(parts);
            for(int j=0;j<parts;++j) localSuns.emplace_back(begin+(j+.5)*interval);
        }
        auto solve=[&](Column& c) {
            const int i=int(&c-cells.data());
            const auto& s=sites[i];
            if(average && !caveCells()[i].empty()) {
                if(c.pending>0.) {
                    exchange(c,c.sunlight/c.pending,c.pending,s.inertia,this,i,
                             begin-.5*c.pending,slopes[i]);
                    c.sunlight=c.pending=0.;
                }
                const double noon=(i%gridW+.5)*tau/gridW+tau*.5;
                const double fraction=positive(before-noon)/positive(before-after);
                const int rollover=midnight[i%gridW] ? std::min(parts-1,int(parts*fraction)) : -1;
                for(int j=0;j<parts;++j) {
                    const auto& sub=localSuns[j];
                    const double irradiance=illumination*sub.flux*fmax(0.,s.normal.dot(sub.dir));
                    exchange(c,irradiance,interval,s.inertia,this,i,sub.time,slopes[i]);
                    c.observe(c.nearAir,j==rollover);
                }
                return;
            }
            const double cosine=average ? daily[i/gridW] : fmax(0.,s.normal.dot(sun.dir));
            c.meter.occulted+=dt*illumination*fmin(sun.flux*cosine,loss[i]);
            c.sunlight+=dt*illumination*fmax(0.,sun.flux*cosine-loss[i]);
            c.pending+=dt;
            const uint64_t offset=(i*37+i/gridW)%20;
            if(!midnight[i%gridW] && (firstTick+offset)/20==(lastTick+offset)/20) return;
            exchange(c,c.sunlight/c.pending,c.pending,s.inertia,this,i,mid+.5*(dt-c.pending),slopes[i]);
            c.sunlight=c.pending=0.;
            c.observe(c.nearAir,midnight[i%gridW]);
        };
#ifdef _MSC_VER
        std::for_each(std::execution::par,cells.begin(),cells.end(),solve);
#else
        std::for_each(cells.begin(),cells.end(),solve);
#endif
        // Horizontal circulation mixes corresponding pressure levels only.
        // Keep reductions in fixed order independently of worker scheduling.
        constexpr uint64_t cadence=100;
        if(lastTick/cadence==firstTick/cadence) return;
        const double elapsed=6.*cadence*double(lastTick/cadence-firstTick/cadence);
        const double rate=-expm1(-elapsed/(solSeconds*2.5));
        double weight[cellCount]{},areaSum=0.;
        Profile global{};
        double energy[layerCount]{},incoming[layerCount]{};
        for(int i=0;i<cellCount;++i) {
            const auto& s=sites[i];
            const auto& c=cells[i];
            weight[i]=exp(-gravity*s.elevation*Mixture(c.gas).molar()/(gasConstant*c.air));
            areaSum+=s.area*weight[i];
            for(int j=0;j<layerCount;++j) {
                const auto& l=c.layers[j];
                energy[j]+=s.area*l.heat();
                for(int k=0;k<gasCount;++k) global[j].gas[k]+=s.area*l.gas[k];
            }
        }
        // Remove the O2 equivalent of the escaping flux at the top.
        const double oxygen=global[layerCount-1].gas[O2];
        const double escape=oxygen>0. ? fmin(1.,escapeRate(sun)*elapsed/oxygen) : 0.;
        for(int j=0;j<layerCount;++j) {
            incoming[j]=energy[j]*rate/areaSum;
            for(double& v:global[j].gas) v*=rate/areaSum;
        }
        double escaped[cellCount]{};
        auto circulate=[&](Column& c) {
            const int i=int(&c-cells.data());
            for(int j=0;j<layerCount;++j) {
                auto& l=c.layers[j];
                const double retained=l.heat()*(1.-rate);
                for(int k=0;k<gasCount;++k)
                    l.gas[k]=(1.-rate)*l.gas[k]+weight[i]*global[j].gas[k];
                l.temperature=(retained+weight[i]*incoming[j])/l.capacity();
            }
            double& top=c.layers.back().gas[O2];
            const double previous=top;
            top-=previous*escape;
            escaped[i]=(previous-top)*sites[i].area;
            c.meter.escape+=(previous-top)*gases[O2].cp*c.layers.back().temperature;
            vertical::equilibrate(c);
            c.observe(c.nearAir,midnight[i%gridW] && !(average && !caveCells()[i].empty()));
        };
#ifdef _MSC_VER
        std::for_each(std::execution::par,cells.begin(),cells.end(),circulate);
#else
        std::for_each(cells.begin(),cells.end(),circulate);
#endif
        double removed=0.;
        for(double amount:escaped) removed+=amount;
        history.escaped+=removed;
    }
};
} // namespace mars
