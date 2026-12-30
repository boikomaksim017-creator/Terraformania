#include "../src/sim/step/climate.hpp"
#include "../src/platform/resources.hpp"
#include "../src/sim/atmosphere/wind.hpp"
#include "../src/sim/atmosphere/vertical.hpp"
#include <cassert>
#include <cstdio>
#include <vector>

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
    const double coarse=trace(1.,1200);
    const double medium=trace(1.,600);
    const double fine=trace(1.,300);
    assert(fabs(medium-fine)<fabs(coarse-fine));
    trace(-1.,600);
}
