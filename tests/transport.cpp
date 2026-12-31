#include "../src/sim/step/climate.hpp"
#include "../src/platform/resources.hpp"
#include "../src/sim/atmosphere/wind.hpp"
#include "../src/sim/atmosphere/vertical.hpp"
#include <cassert>
#include <cstdio>
#include <limits>
#include <vector>
#ifdef _WIN32
#include "../src/compute/d3d11/co2_d3d.hpp"
#endif

using namespace mars;
namespace {
constexpr int row=gridH/2;
constexpr int origin=row*gridW+gridW-1;
constexpr int east=row*gridW;
constexpr int west=origin-1;

struct Totals {
    Inventory gas{};
    double cloud=0.,liquid=0.,energy=0.;
};
Totals inventory(const std::vector<Column>& cells,const std::vector<Site>& sites) {
    Totals b;
    for(int i=0;i<cellCount;++i) {
        const double a=sites[i].area;
        const auto& c=cells[i];
        assert(c.valid());
        for(int k=0;k<gasCount;++k) b.gas[k]+=a*c.gas[k];
        double heat=0.;
        for(const auto& l:c.layers) {
            b.liquid+=a*l.drops;
            b.cloud+=a*l.cloud;
            heat+=l.heat();
        }
        b.energy+=a*(heat+wind::kinetic(c));
    }
    return b;
}
void check(const Totals& a,const Totals& b,double potential) {
    for(int k=0;k<gasCount;++k)
        assert(fabs(a.gas[k]-b.gas[k])<=1.e-11*(1.+a.gas[k]));
    assert(fabs(a.cloud-b.cloud)<1.e-11*(1.+a.cloud));
    assert(fabs(a.liquid-b.liquid)<1.e-11*(1.+a.liquid));
    assert(fabs((b.energy+potential)/a.energy-1.)<2.e-12);
}
void seed(std::vector<Column>& cells,const std::vector<Site>& sites,Gas gas,double pressure,double t) {
    const double scale=gasConstant*t/(gases[gas].molar*gravity);
    for(int i=0;i<cellCount;++i) {
        auto& c=cells[i];
        c.wind={};
        c.gas={}; c.haze=0.;
        c.gas[gas]=pressure*exp(-sites[i].elevation/scale)/gravity;
        c.air=c.nearAir=t;
        c.stratify();
    }
}

void rest() {
    // At a common elevation each side has the same pressure, despite
    // kilometre-scale relief. A spurious downslope jet must not form.
    auto cells=Climate().cells;
    for(auto g:{CO2,N2}) {
        seed(cells,grid(),g,g==CO2 ? 610. : 100000.,g==CO2 ? 205. : 289.);
        const auto initial=inventory(cells,grid());
        const double potential=wind::advance(cells,grid(),3600.);
        check(initial,inventory(cells,grid()),potential);
        double speed=0.;
        for(const auto& c:cells) for(auto v:c.wind) speed=fmax(speed,v.speed());
        std::printf("Hydrostatic %s, MOLA, max %.6g m/s\n",g==CO2?"CO2":"N2",speed);
        assert(speed<1.e-7);
        // Add an overpressure. Air must diverge into both neighbours
        // across the longitude seam, uphill or downhill as appropriate.
        auto& source=cells[origin];
        source.gas[g]*=1.1;
        source.stratify();
        const auto before=inventory(cells,grid());
        const double start=source.gas[g];
        const double work=wind::advance(cells,grid(),240.);
        assert(cells[east].wind[3].east>0. && cells[west].wind[3].east<0.);
        assert(source.gas[g]<start && fabs(work)>0.);
        check(before,inventory(cells,grid()),work);
    }
}
void verticalExchange() {
    Stratum lower{},upper{};
    lower.gas[CO2]=2.; upper.gas[CO2]=4.;
    lower.cloud=.1; lower.drops=.03;
    Wind a{15.,-4.},b{-9.,5.};
    const auto energy=[&]{return lower.heat()+upper.heat()+.5*(wind::mass(lower)*a.squared()+wind::mass(upper)*b.squared());};
    const auto impulse=[&]{return wind::mass(lower)*a.east+wind::mass(upper)*b.east;};
    const double heat=energy(),momentum=impulse();
    vertical::move(lower,upper,1.,&a,&b);
    assert(fabs(energy()-heat)<1.e-8 && fabs(impulse()-momentum)<1.e-10);
    assert(upper.temperature>205. && b.east>-9. && b.east<15.);
}

// Host binding for wind.hlsl. The last packet is the pressure geometry,
// not another column. Use only transferred values, including the already
// rotated surface layer, without calling the reference CPU rotation.
struct WindDevice final:co2::Backend {
    using Status=co2::Status;
    enum Fault { none,memory,partial,truncated,device,finiteError,nonfinite } fault=none;
    unsigned calls=0;
    bool supportsWind() const noexcept override { return true; }
    Status dispatch(const co2::Input*,co2::Result*,unsigned,co2::Times&) noexcept override {
        return Status::unavailable;
    }
    Status windFields(const wind::Input* in,wind::Result* out,unsigned n,co2::Times& times) noexcept override {
        assert(n==cellCount+1);
        ++calls;
        if(fault==memory) return Status::memory;
        const auto& ratios=in[n-1];
        for(unsigned i=0;i<n-1;++i) {
            // Silently report success with half the old batch still in
            // the buffer. This also covers a stale audited longitude.
            if(fault==truncated && i==cellCount/2) return Status::ready;
            if(fault==partial && i==cellCount/2) {
                out[0].v[1].east+=1.;
                return Status::invalid;
            }
            const auto& c=in[i];
            double h=c.base;
            for(int j=0;j<layerCount;++j) {
                out[i].phi[j]=h+ratios.v[j].east*c.thermal[j];
                h+=ratios.v[j].north*c.thermal[j];
                const double x=c.v[j].east,y=c.v[j].north;
                out[i].v[j]=j ? Wind{x*c.cosine+y*c.sine,y*c.cosine-x*c.sine} : c.v[j];
            }
        }
        if(fault==device) return Status::device;
        // After a successful first call the next audit is at longitude
        // index 1. The last cell is outside that audit.
        if(fault==finiteError) out[1].phi[layerCount-1]+=.25;
        if(fault==nonfinite) out[n-2].v[3].north=std::numeric_limits<double>::quiet_NaN();
        times={.25,.5,.125,.375};
        return Status::ready;
    }
};

void sameTransport(const std::vector<Column>& cpu,const std::vector<Column>& hybrid) {
    for(int i=0;i<cellCount;++i) {
        const auto& a=cpu[i];
        const auto& b=hybrid[i];
        assert(a.gas==b.gas && a.haze==b.haze && a.air==b.air && a.nearAir==b.nearAir);
        for(int j=0;j<layerCount;++j) {
            const auto& p=a.layers[j];
            const auto& q=b.layers[j];
            assert(a.wind[j].east==b.wind[j].east && a.wind[j].north==b.wind[j].north);
            assert(p.gas==q.gas && p.temperature==q.temperature && p.cloud==q.cloud && p.drops==q.drops);
        }
    }
}

void compareDevice(co2::Backend& device,const std::vector<Column>& start,const char* name) {
    auto cpu=start,hybrid=start;
    wind::Batch batch;
    batch.enable(device);
    constexpr unsigned bytes=16+(cellCount+1)*(sizeof(wind::Input)+sizeof(wind::Result));
    const auto initial=inventory(start,grid());
    unsigned count=0;
    double potential=0.;
    for(double dt:{600.,3600.,1200.,300.}) {
        const double work=wind::advance(cpu,grid(),dt);
        const double paired=wind::advance(hybrid,grid(),dt,&batch);
        ++count;
        assert(batch.status==co2::Status::ready && batch.certified && batch.scratch);
        assert(batch.completed==count && batch.bytes==count*bytes);
        assert(work==paired);
        sameTransport(cpu,hybrid);
        potential+=paired;
    }
    check(initial,inventory(hybrid,grid()),potential);
    std::printf("Wind %s: %u FP64 batches, %u bytes, all %d layers and potential equal to CPU\n",
                name,batch.completed,batch.bytes,cellCount*layerCount);
    batch.reset();
    assert(!batch.completed && !batch.bytes && batch.certified && batch.status==co2::Status::ready);
}

void hybridTransport() {
    auto start=Climate().cells;
    for(int i=0;i<cellCount;++i) {
        auto& c=start[i];
        for(int j=0;j<layerCount;++j) {
            const double z=grid()[i].normal.z;
            c.wind[j]={(11.+j)*sqrt(1.-z*z),-4.+j+z};
            // Isolate transport: supersaturation would transfer mass from
            // vapour to cloud and invalidate the per-species inventory.
            c.layers[j].gas[Vapour]=0.;
        }
        auto& l=c.layers[i%layerCount];
        l.cloud=.003;
        l.drops=.001;
        c.collectAir();
    }
    WindDevice emulated;
    compareDevice(emulated,start,"emulated");
    assert(emulated.calls==4);
    // Warm up the reusable buffers, then fail mid-run. The previous
    // rotation and the surface friction must not be applied twice.
    auto first=start;
    const double warm=wind::advance(first,grid(),600.);
    auto twice=first;
    const double failed=wind::advance(twice,grid(),1200.);
    auto final=twice;
    const double after=wind::advance(final,grid(),300.);
    using Status=co2::Status;
    for(auto fault:{WindDevice::memory,WindDevice::partial,WindDevice::truncated,WindDevice::device,
                    WindDevice::finiteError,WindDevice::nonfinite}) {
        auto cells=start;
        WindDevice device;
        wind::Batch batch;
        batch.enable(device);
        assert(wind::advance(cells,grid(),600.,&batch)==warm && batch.completed==1);
        sameTransport(first,cells);
        device.fault=fault;
        assert(wind::advance(cells,grid(),1200.,&batch)==failed);
        const auto expected=fault==WindDevice::memory ? Status::memory :
            (fault==WindDevice::device ? Status::device : Status::invalid);
        assert(batch.status==expected && !batch.scratch && batch.completed==1);
        sameTransport(twice,cells);
        device.fault=WindDevice::none;
        batch.reset();
        assert(wind::advance(cells,grid(),300.,&batch)==after);
        assert(device.calls==2 && !batch.completed && !batch.bytes && batch.status==expected);
        sameTransport(final,cells);
    }
    std::puts("Wind memory, partial and stale output, device loss, finite error and NaN: CPU retry and continuation passed.");
#ifdef _WIN32
    co2::DirectCompute warp;
    assert(warp.init(true)==Status::ready);
    if(warp.supportsWind()) compareDevice(warp,start,"DirectCompute WARP");
    else std::puts("Wind WARP: FP64 unavailable on this adapter.");
#endif
}
double trace(double direction,int dt) {
    auto flat=grid();
    for(auto& site:flat) site.elevation=0.;
    auto cells=Climate().cells;
    seed(cells,flat,CO2,610.,205.);
    for(int i=0;i<cellCount;++i) {
        const double z=flat[i].normal.z;
        for(auto& v:cells[i].wind) v.east=direction*35.*sqrt(1.-z*z);
    }
    const double amount=1000./flat[origin].area;
    auto& c=cells[origin];
    auto& l=c.layers[3];
    l.gas[CH4]=amount; l.gas[CO2]-=amount;
    l.cloud=2.*amount; l.drops=.5*amount;
    c.collectAir();
    const auto initial=inventory(cells,flat);
    const int target=direction>0. ? east : west;
    const int back=direction>0. ? west : east;
    double potential=0.,peak=0.;
    int time=0;
    for(int seconds=dt;seconds<=10800;seconds+=dt) {
        potential+=wind::advance(cells,flat,dt);
        const double arrived=cells[target].gas[CH4]*flat[target].area;
        if(seconds==dt) {
            assert(arrived>0. && cells[target].haze>0.);
            assert(cells[target].layers[3].drops>0.);
            assert(cells[target].wind[0].speed()<cells[target].wind[3].speed());
            assert(cells[row*gridW+gridW/2].gas[CH4]==0.);
        }
        if(arrived>peak) { peak=arrived;time=seconds; }
        assert(arrived>cells[back].gas[CH4]*flat[back].area);
    }
    const auto final=inventory(cells,flat);
    check(initial,final,potential);
    std::printf("Tracer %s dt %d s: neighbour peak %.6f kg at %d s; CH4 %.9f kg, cloud %.9f kg, drops %.9f kg, energy %.3g\n",
        direction>0.?"east":"west",dt,peak,time,final.gas[CH4],final.cloud,final.liquid,final.energy/initial.energy-1.);
    assert(time>=3600 && time<=7200 && peak>300. && peak<500.);
    return peak;
}
}
int main() {
    assert(loadPlanet());
    const Wind initial{20.,0.};
    const auto north=wind::coriolis(initial,.5,1800.);
    const auto south=wind::coriolis(initial,-.5,1800.);
    assert(north.north<0. && south.north>0. && fabs(north.north+south.north)<1.e-11);
    assert(fabs(north.squared()-initial.squared())<1.e-10);
    assert(wind::coriolis(initial,0.,1800.).north==0.);
    rest();
    verticalExchange();
    hybridTransport();
    const double coarse=trace(1.,1200);
    const double medium=trace(1.,600);
    const double fine=trace(1.,300);
    assert(fabs(medium-fine)<fabs(coarse-fine));
    trace(-1.,600);
}
