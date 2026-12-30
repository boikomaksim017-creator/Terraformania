#include "climate.hpp"

namespace mars {
void Climate::initCaves(const std::vector<std::array<double,2>>& legacy) {
    for(int i=0;i<cellCount;++i)
        for(int id:caveCells()[i]) {
            caves[id]={};
            const auto old=legacy.empty() ? std::array<double,2>{} : legacy[id];
            caves[id].fill(cave::plans()[id],cells[i],grid()[i],old[0],old[1]*caverns()[id].walls());
        }
}

Climate::Climate():cells(cellCount) {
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

Column Climate::local(Vec point,double seconds) const {
    const double lon=point.longitude(),lat=point.latitude();
    const int index=cellIndex(lon,lat);
    const Site& cell=grid()[index];
    Column c=cells[index];
    const Mixture mix(c.gas);
    const double dz=atlas().elevation(lon,lat)-cell.elevation;
    const double ratio=exp(-gravity*dz*mix.molar()/(gasConstant*c.air));
    for(auto& l:c.layers) for(double& gas:l.gas) gas*=ratio;
    c.collectAir();
    c.pending=c.sunlight=0.;
    const double ti=atlas().thermalInertia(lon,lat);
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
        exchange(c,light,dt,ti>0. ? ti : cell.inertia,nullptr,0,sun.time,0.,nullptr,nullptr,cosZenith);
        double nextHour=Sun(initialTime+(i+1)*dt).hour(lon);
        c.observe(surfaceAir(c,Mixture(c.gas)),nextHour<hour);
        hour=nextHour;
    }
    return c;
}

double Climate::gradient(int i) const {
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

} // namespace mars
