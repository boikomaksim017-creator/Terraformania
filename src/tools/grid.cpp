// Standalone resolution experiment. One copy of the complete simulation
// per grid, without using the game's save files, renderer or session.
#include "../sim/core/world.hpp"
#include "../platform/resources.hpp"
#ifdef _WIN32
#include "../compute/d3d11/co2_d3d.hpp"
#include "../compute/cuda/driver.hpp"
#include "grid_suite.hpp"
#endif
#include <chrono>
#include <cstdio>
#include <cstring>
#include <stdexcept>

namespace {
using namespace mars;

void require(bool ok,const char* message) {
    if(!ok) throw std::runtime_error(message);
}

void checkGeometry() {
    double area=0.,weight=0.,volume=0.,measured=0.;
    std::vector<double> covered(cellCount);
    const auto& sites=iceGrid();
    const auto& radar=atlas().polar;
    Glacier sheet;
    for(int i=0;i<radarSize;++i) {
        const double a=(i/radarW%radarH+.5)*deg*.25;
        measured+=radar[i]*radius*radius*deg*2.*sin(a)*sin(.125*deg);
    }
    for(int i=0;i<iceSize;++i) {
        const auto& s=sites[i];
        covered[s.cell]+=s.area;
        volume+=sheet.h[i]*s.area;
    }
    for(int i=0;i<cellCount;++i) {
        const auto& s=grid()[i];
        require(s.area>0. && s.inertia>0. && s.weight>0. &&
                cellIndex(s.normal.longitude(),s.normal.latitude())==i,"invalid grid cell");
        area+=s.area;
        weight+=s.weight*s.area;
        const int row=i/gridW;
        const bool polar=row<polarRows || row>=gridH-polarRows;
        require(fabs(covered[i]/s.area-(polar ? 1. : 0.))<1.e-10,"polar tile coverage");
    }
    require(fabs(area/planetArea-1.)<1.e-10 && fabs(weight/planetArea-1.)<1.e-10,"planet area or pressure weights");
    require(measured>0. && fabs(volume/measured-1.)<1.e-10,"initial polar ice volume");
    if constexpr(gridScale==8) {
        // TES area integral over [179.625,180] E, [0,.375] N. The source
        // samples span two rows and two columns, each cut by a half pixel.
        const int i=(gridH/2-1)*gridW+gridW/2-1;
        require(fabs(grid()[i].inertia-45.22222839216)<1.e-8,"shared TES pixel");
    }
    require(fabs(soil::deposit(radial(85.*deg,43.*deg)).coverage-.92)<1.e-12,"Utopia footprint");
    require(fabs(soil::deposit(radial(199.*deg,40.*deg)).coverage-.95)<1.e-12,"Arcadia footprint");
    std::printf("grid=%dx%d columns=%d columns_MiB=%.1f ice_tiles=%d ice_km3=%.5f\n",
                gridW,gridH,cellCount,double(sizeof(Column))*cellCount/1048576.,iceSize,volume*1.e-9);
}

struct Sample {
    double ground,air,dry,ice,gas,vapour,bound,sheet;
};
using Reference=std::vector<Sample>;

void checkStep(const World& world,const Budget& initial,Reference* reference,bool hybrid) {
    const auto& climate=world.climate;
    const auto& p=climate.archive.recent.last();
    const double waterError=p[stats::Water]/initial.water()-1.;
    const double carbonError=p[stats::Carbon]/initial.carbon()-1.;
    const double residual=p[stats::Residual]/(planetArea*world.seconds());
    std::printf("hour=%.0f H2O_rel=%.3g CO2_rel=%.3g energy_W_m2=%.3g accepted=%u/%u\n",
                world.seconds()/3600.,waterError,carbonError,residual,world.co2Accepted,world.co2Active);
    require(climate.archive.valid(world.seconds()) && p[stats::Time]==world.seconds(),"invalid diagnostics");
    require(fabs(waterError)<1.e-10 && fabs(carbonError)<1.e-10 && fabs(residual)<.01,"planet balance");
    for(int i=0;i<caveCount;++i) require(climate.caves[i].valid(cave::plans()[i]),"invalid cave");
    for(int i=0;i<cellCount;++i) {
        const auto& c=climate.cells[i];
        if(!c.valid()) {
            std::fprintf(stderr,"cell %d: invalid column\n",i);
            throw std::runtime_error("invalid physical state");
        }
        if(!reference) continue;
        auto& r=(*reference)[i];
        if(!hybrid) r={c.ground,c.nearAir,c.dry,c.ice,c.gas[CO2],c.gas[Vapour],c.bound,c.sheetMass()};
        else if(!(fabs(c.ground-r.ground)<.001 && fabs(c.nearAir-r.air)<.002 &&
                  fabs(c.dry-r.dry)<1.e-5 && fabs(c.ice-r.ice)<1.e-6 &&
                  fabs(c.gas[CO2]-r.gas)<1.e-5 && fabs(c.gas[Vapour]-r.vapour)<1.e-5 &&
                  fabs(c.bound-r.bound)<1.e-6 && fabs(c.sheetMass()-r.sheet)<1.e-5)) {
            std::fprintf(stderr,"cell %d deltas: ground=%g air=%g dry=%g ice=%g CO2=%g H2O=%g bound=%g sheet=%g\n",
                         i,c.ground-r.ground,c.nearAir-r.air,c.dry-r.dry,c.ice-r.ice,
                         c.gas[CO2]-r.gas,c.gas[Vapour]-r.vapour,c.bound-r.bound,c.sheetMass()-r.sheet);
            throw std::runtime_error("column exceeds CPU tolerance");
        }
    }
}

struct Timing { double median=0.,p95=0.; };

Timing report(const char* mode,const char* field,std::array<double,20> values) {
    std::sort(values.begin(),values.end());
    if(values.front()<0.) {
        std::printf("%s %s unavailable\n",mode,field);
        return {};
    }
    const Timing result{(values[9]+values[10])*.5,values[18]};
    std::printf("%s %s n=20 median=%.3f p95=%.3f\n",mode,field,result.median,result.p95);
    return result;
}

Timing run(const char* mode,bool bench,Reference* reference,Climate::Hybrid* hybrid=nullptr) {
    Timing timing;
    std::printf("%s  |  Подготовка мира и проверка первого часа\n",mode);
    World world;
    const auto initial=world.climate.budget();
    const unsigned tiles=hybrid ? (cellCount+hybrid->limit-1)/hybrid->limit : 0;
    auto step=[&] {
        const auto before=hybrid ? hybrid->batches : 0;
        world.integrate(600,false,hybrid);
        if(hybrid) require(hybrid->status==co2::Status::ready && hybrid->batches-before==tiles &&
                           world.co2Active==cellCount && world.co2Accepted>0,
                           "incomplete hybrid step or no predictions accepted");
    };
    step();
    checkStep(world,initial,reference,hybrid!=nullptr);
    if(bench) {
        using Clock=std::chrono::steady_clock;
        for(int i=0;i<2;++i) step();
        std::array<double,20> values;
        std::array<co2::Times,20> counters;
        for(size_t i=0;i<values.size();++i) {
            const auto start=Clock::now();
            step();
            values[i]=std::chrono::duration<double,std::milli>(Clock::now()-start).count();
            if(hybrid) counters[i]=hybrid->times;
            if((i+1)%5==0) std::printf("%s  |  Замеры %zu/20\n",mode,i+1);
        }
        timing=report(mode,"step_ms",values);
        require(timing.median>0. && std::isfinite(timing.p95),"invalid step timer");
        if(hybrid) {
            auto field=[&](const char* name,auto member) {
                for(size_t i=0;i<values.size();++i) values[i]=double(counters[i].*member);
                report(mode,name,values);
            };
            field("upload_bytes",&co2::Times::bytes);
            field("download_bytes",&co2::Times::download);
            field("skipped_bytes",&co2::Times::skipped);
            field("passes",&co2::Times::passes);
            field("upload_ms",&co2::Times::upload);
            field("wait_ms",&co2::Times::wait);
            field("read_ms",&co2::Times::read);
            field("device_ms",&co2::Times::compute);
        }
        checkStep(world,initial,nullptr,hybrid!=nullptr);
    }
    // Test the equatorward boundary in both caps after the timing window.
    auto& climate=world.climate;
    const int north=polarRows*gridW-1,south=cellCount-1-north;
    for(int i:{north,south}) climate.cells[i].ice=.75*densityIce;
    const double prior=climate.budget().ice;
    climate.sheet.advance(climate.cells,solSeconds);
    for(int i:{north,south}) require(climate.cells[i].ice==.5*densityIce,"polar frost transfer");
    require(fabs(climate.budget().ice/prior-1.)<1.e-10,"glacier mass balance");
    return timing;
}
} // namespace

int main(int argc,char** argv) try {
    // Double-click runs this resolution only. The worker path with explicit
    // arguments stays usable in scripts, without starting another launcher.
#ifdef _WIN32
    if(argc==1) return mars::bench::launch(false,false,true);
    if(argc==2 && !std::strcmp(argv[1],"--report-warp")) return mars::bench::launch(false,true,false);
#endif
    std::setvbuf(stdout,nullptr,_IONBF,0);
    bool bench=false,hybrid=false,geometry=false;
#ifdef _WIN32
    bool warp=false,cpuOnly=false,direct=false,nvidia=false;
#endif
    for(int i=1;i<argc;++i) {
        if(!std::strcmp(argv[i],"--bench")) bench=true;
        else if(!std::strcmp(argv[i],"--geometry")) geometry=true;
#ifdef _WIN32
        else if(!hybrid && !std::strcmp(argv[i],"--cpu")) cpuOnly=true;
        else if(!cpuOnly && !hybrid) {
            const bool all=!std::strcmp(argv[i],"--column-all");
            warp=!std::strcmp(argv[i],"--column-warp");
            direct=warp || all || !std::strcmp(argv[i],"--column-gpu");
            nvidia=all || !std::strcmp(argv[i],"--column-cuda");
            require(direct || nvidia,"unsupported grid option");
            hybrid=true;
        }
#endif
        else throw std::invalid_argument("unsupported grid option");
    }
    require(!geometry || (!bench && !hybrid),"--geometry is a separate check");
    require(mars::loadPlanet(),"cannot load planet data");
    checkGeometry();
    if(geometry) return 0;
    Reference reference(hybrid ? mars::cellCount : 0);
    [[maybe_unused]] const auto cpu=run("CPU",bench,hybrid ? &reference : nullptr);
#ifdef _WIN32
    if(hybrid) {
        bool measured=false,failed=false;
        auto measure=[&](auto& device,const char* mode,const char* adapter) {
            mars::Climate::Hybrid batch(device);
            require(bool(batch.work),"no hybrid workspace");
            std::printf("mode=%s tile_capacity=%u scratch_bytes=%zu mirror_bytes=%zu winds_bytes=%zu "
                        "device_buffers_bytes=%zu adapter=%s\n",mode,batch.limit,batch.work->bytes+sizeof(*batch.work),
                        size_t(device.mirrorBytes),mars::cellCount*sizeof(mars::horizontal::Result),
                        size_t(device.bufferBytes),adapter);
            const auto accelerated=run(mode,bench,&reference,&batch);
            if(bench) {
                const double ratio=cpu.median/accelerated.median;
                std::printf("RESULT %dx%d CPU_ms=%.3f %s_ms=%.3f ratio=%.4f CPU_p95_ms=%.3f %s_p95_ms=%.3f\n",
                            mars::gridW,mars::gridH,cpu.median,mode,accelerated.median,ratio,cpu.p95,mode,accelerated.p95);
                std::printf("Медиана шага CPU %.2f мс, CPU + %s %.2f мс. "
                            "Время шага изменилось на %+.1f %%\n",
                            cpu.median,mode,accelerated.median,100.*(1./ratio-1.));
            }
            measured=true;
        };
        // One accelerator at a time. A failed implementation must not
        // suppress the independent run or be timed as CPU fallback.
        if(direct) try {
            mars::co2::DirectCompute device;
            const auto status=device.init(warp);
            const auto adapter=mars::bench::utf8(device.adapter);
            const auto* mode=warp ? "WARP" : "GPU";
            if(status==mars::co2::Status::ready) measure(device,mode,adapter.c_str());
            else std::fprintf(stderr,"%s unavailable adapter=%s status=%d\n",mode,adapter.c_str(),int(status));
        } catch(const std::exception& e) {
            failed=true;
            std::fprintf(stderr,"DirectCompute: %s\n",e.what());
        }
        if(nvidia) {
            mars::cuda::Device device;
            const auto& d=device.driver;
            try {
                const auto status=device.init();
                std::printf("CUDA adapter=%s driver_api=%d compute_capability=%d status=%d\n",
                            d.adapter,d.version,d.capability,int(status));
                if(status==mars::co2::Status::ready) measure(device,"CUDA",d.adapter);
                else std::fprintf(stderr,"CUDA unavailable operation=%s error=%d. Замеры CPU сохранены.\n",
                                  d.operation,d.error);
            } catch(const std::exception& e) {
                failed=true;
                std::fprintf(stderr,"CUDA: %s operation=%s error=%d\n",e.what(),d.operation,d.error);
            }
        }
        if(failed) return 1;
        if(!measured) return 3;
    }
#endif
    return 0;
} catch(const std::bad_alloc&) {
    std::fprintf(stderr,"Недостаточно памяти для этой сетки.\n");
    return 4;
} catch(const std::exception& e) {
    std::fprintf(stderr,"grid: %s\n",e.what());
    return 1;
}
