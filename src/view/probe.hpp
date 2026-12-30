#pragma once
#include "../render/ground.hpp"
#include "../render/globe.hpp"
#include <limits>
#include <optional>
#include <string>

namespace mars::probe {
// Read only the published state. Depth is positive down from the current
// surface. A bookmark stores coordinates and material, never a screen pixel
// or a pointer into a simulation buffer.
enum class Part { outside,air,surface,soil,water,dry,gas,skin,rock };
enum class Field { none,temp,pressure,humidity,bound,water,dry,buried,clouds,balance,wind,
                   height,density,pores,liquid,grain,gas,conductivity,flow,solar,infrared,end };
constexpr const wchar_t* grains[]={L"Пыль",L"Песок",L"Реголит",L"Базальт",L"Осадочные породы"};
constexpr const wchar_t* rocks[]={L"Базальт",L"Слоистый камень",L"Брекчия",L"Окатанный камень"};
constexpr const wchar_t* faces[]={L"Дно",L"Стенка",L"Свод"};
struct Metric { const wchar_t* name; const wchar_t* unit; double low,high; };
constexpr Metric metrics[]={
    {L"Рельеф",L"м",-9000.,23000.}, {L"Температура",L"°C",-140.,20.},
    {L"Давление",L"Па",0.,1200.}, {L"Влажность",L"%",0.,100.},
    {L"Связанная вода",L"кг/м²",0.,.4}, {L"Лёд H₂O",L"м",0.,4000.},
    {L"Лёд CO₂",L"м",0.,3.}, {L"Лёд в пласте",L"м",0.,500.},
    {L"Облака · τ",L"",0.,cloudMax}, {L"Рад. баланс",L"Вт/м²",-balanceMax,balanceMax},
    {L"Ветер",L"м/с",0.,windMax},
    {L"Высота MOLA",L"м",-9000.,23000.}, {L"Плотность",L"кг/м³",0.,3300.},
    {L"Свободные поры",L"%",0.,100.}, {L"Жидкая вода",L"кг/м²",0.,1.}, {L"Доля по массе",L"%",0.,100.},
    {L"Мольная доля",L"%",0.,100.}, {L"Теплопроводность",L"Вт/(м·К)",0.,3.},
    {L"Поток тепла ↓",L"Вт/м²",-50.,50.}, {L"Свет поглощён",L"Вт/м²",0.,700.},
    {L"ИК-излучение",L"Вт/м²",0.,500.}
};
static_assert(std::size(metrics)==int(Field::end));
inline Field fromMap(Chart c) {
    constexpr Field map[]={Field::none,Field::temp,Field::pressure,Field::humidity,
                           Field::bound,Field::water,Field::dry,Field::buried,Field::clouds,Field::balance,Field::wind};
    static_assert(std::size(map)==int(Chart::wind)+1);
    return map[int(c)];
}
constexpr double missing=std::numeric_limits<double>::quiet_NaN();
struct Scale {
    Field field;
    double lo,hi;
    bool adaptive=false;
    explicit Scale(Field f):field(f),lo(metrics[int(f)].low),hi(metrics[int(f)].high) {}
    void fit(double minimum,double maximum) {
        if(minimum>maximum) return;
        adaptive=true;
        const double pad=minimum==maximum ? fmax(.0001,fabs(minimum)*.001) : 0.;
        lo=minimum-pad; hi=maximum+pad;
        if(field==Field::balance) { hi=fmax(fabs(lo),fabs(hi)); lo=-hi; }
    }
    bool logarithmic() const {
        return !adaptive && (field==Field::water || field==Field::dry || field==Field::buried ||
                             field==Field::clouds || field==Field::wind);
    }
    double position(double v) const {
        if(logarithmic()) {
            if(field==Field::water) return iceScale(v);
            if(field==Field::buried) return buriedScale(v);
            if(field==Field::clouds) return cloudScale(v);
            if(field==Field::wind) return windScale(v);
            return log1p(1000.*v)/log(3001.);
        }
        if(field==Field::balance && !adaptive) return balanceScale(v);
        return (v-lo)/(hi-lo);
    }
    double label(double t) const {
        if(logarithmic()) {
            if(field==Field::water) return iceMetres(t);
            if(field==Field::wind) return windSpeed(t);
            return expm1(t*log1p(1000.*hi))/1000.;
        }
        if(field==Field::balance && !adaptive) return balanceFlux(t);
        return lo+t*(hi-lo);
    }
};
struct Location {
    Vec p{};
    Part part=Part::outside;
    double depth=0.;
    int index=0,room=-1,caveId=-1;
    double width=0.,height=0.,crater=0.;
    uint64_t impactTick=0;
    bool globe=false;
    double overburden=0.;
    bool buriedRock=false;
    bool valid() const { return part!=Part::outside; }
    bool chamber() const { return part==Part::gas || part==Part::skin; }
    bool atmosphere() const { return part==Part::air || part==Part::gas; }
    bool frozen() const { return part==Part::water || part==Part::dry; }
    static Location surface(Vec v) {
        Location s{v,Part::surface};
        s.globe=true;
        return s;
    }
};

// One set of hydrostatic boundaries and soil coefficients per column of the
// climate mesh. The top air volume has no finite upper edge. Its centre is
// the last resolved height displayed by the section.
struct Profile {
    const int cell;
    const Column& c;
    soil::Medium medium;
    std::array<AirLayer,layerCount> air;
    mutable std::optional<optics::Diagnostics> flux;
    mutable double instant=0.;
    explicit Profile(const Climate& state,Vec p)
        :cell(cellIndex(p.longitude(),p.latitude())),c(state.cells[cell]),medium(c.medium(grid()[cell].inertia)) {
        for(int i=0;i<layerCount;++i) air[i]=layerAt(c,i);
    }
    // Shared across the layers and screen pixels in a single published cell.
    const optics::Diagnostics& radiation(const Climate& state,const Sun& sun,const Sky& sky) const {
        if(!flux || instant!=sun.time) {
            flux=radiationAt(state,cell,sun,sky);
            instant=sun.time;
        }
        return *flux;
    }
    int layer(double altitude) const {
        int i=0;
        while(i+1<layerCount && altitude>=air[i].top) ++i;
        return i;
    }
    static int edge(double d) {
        return int(std::lower_bound(soil::z+1,soil::z+soil::n,d)-soil::z);
    }
    double temp(double d) const {
        if(d>soil::z[soil::n] || d<0.) return missing;
        const int i=edge(d);
        const double t=(d-soil::z[i-1])/(soil::z[i]-soil::z[i-1]);
        const double upper=i==1 ? thermal::baseT(c) : c.node(i-1);
        return upper+t*(c.node(i)-upper);
    }
    double heat(double d) const {
        if(d>soil::z[soil::n] || d<0.) return missing;
        const int i=edge(d);
        return medium.k[i]*((i==1?thermal::baseT(c):c.node(i-1))-c.node(i));
    }
};
struct Context {
    const Climate& state;
    Sun sun;
    Sky sky;
    Field field;
    int species=0;
    Context(const Climate& c,double seconds,Field f,int s=0):state(c),sun(seconds),sky(sun),field(f),species(s) {}
    Metric metric() const {
        auto m=metrics[int(field)];
        if(field==Field::gas) m.name=gases[species%gasCount].name;
        if(field==Field::grain) m.name=grains[species%soil::grains];
        return m;
    }
};
struct Sample {
    const Context& env;
    const Profile& profile;
    const Column& c;
    Location where;
    Deposit ice;
    Sample(const Context& context,const Profile& data,Location loc,Deposit dep)
        :env(context),profile(data),c(data.c),where(loc),ice(dep) {}
    const cave::Zone& zone() const { return env.state.caves[where.caveId].zone[where.room]; }
    const optics::Diagnostics& radiation() const { return profile.radiation(env.state,env.sun,env.sky); }
    const cave::Chamber& chamber() const { return cave::plans()[where.caveId].room[where.room]; }
    int windLayer() const { return where.globe ? fields.windLayer : where.part==Part::air ? where.index : 0; }
    double rockDepth() const { return fmax(0.,where.depth-ice.dry-ice.water); }
    int bed() const { return soil::layer(rockDepth()); }
    thermal::State block() const {
        if(where.buriedRock) {
            const double t=profile.temp(rockDepth());
            return {t,t};
        }
        const auto& group=where.caveId>=0?zone().stones:c.stones;
        return group.sample(where.index,where.height);
    }
    double frozenSample(bool flow) const {
        if((where.part==Part::water && c.waterDepth()<=0.) ||
           (where.part==Part::dry && c.dry<=0.)) return missing;
        return thermal::iceAt(c,where.depth,ice.dry,ice.water,flow);
    }
    const soil::Bed& material() const { return c.strata.bed[bed()]; }
    double deltaCO2() const {
        const double p=Mixture(c.gas).partial(c.gas[CO2],CO2);
        return p>0. ? c.ground-dryPoint(p) : missing;
    }
    double gasPercent(int species) const {
        const auto& g=where.part==Part::gas ? zone().air.gas : c.layers[where.index].gas;
        return 100.*Mixture(g).fraction(g[species],Gas(species));
    }
    double temperature() const {
        switch(where.part) {
            case Part::air: return profile.air[where.index].temperature;
            case Part::gas: return zone().air.t;
            case Part::skin: return zone().average(chamber(),where.index).t;
            case Part::surface: return c.skinT();
            case Part::rock: return block().skin;
            case Part::water: case Part::dry: return frozenSample(false);
            case Part::soil: return profile.temp(rockDepth());
            default: return profile.temp(where.depth);
        }
    }
    double value(Field f) const {
        const auto a=where.part;
        const bool surface=a==Part::surface;
        const bool soilHere=a==Part::soil && rockDepth()<=soil::z[soil::n];
        const bool exterior=a==Part::air || surface;
        switch(f) {
        case Field::temp: return where.globe ? c.nearAir-273.15 : temperature()-273.15;
        case Field::height: return atlas().elevation(where.p.longitude(),where.p.latitude())-where.depth;
        case Field::pressure:
            if(a==Part::gas) return zone().pressure(chamber());
            if(surface) return Mixture(c.gas).pressure();
            if(a==Part::air) return profile.air[where.index].pressure;
            break;
        case Field::humidity:
            if(a==Part::gas) return 100.*zone().humidity(chamber());
            if(exterior) return profile.air[surface?0:where.index].relative;
            break;
        case Field::density:
            if(a==Part::rock) return thermal::stone[where.index].rho;
            if(a==Part::gas) return Mixture(zone().air.gas).mass/zone().space(chamber());
            if(a==Part::air) return profile.air[where.index].density;
            if(soilHere) return material().mass()/soil::width(bed());
            if(where.frozen()) return a==Part::dry ? densityCO2 : densityIce;
            break;
        case Field::gas:
            if(where.atmosphere() || surface) return gasPercent(env.species%gasCount);
            break;
        case Field::grain:
            if(soilHere) return 100.*material().kg[env.species%soil::grains]/material().mass();
            break;
        case Field::pores:
            if(soilHere) return 100.*material().empty(soil::width(bed()))/soil::width(bed());
            break;
        case Field::liquid:
            if(surface) return c.liquid;
            if(soilHere) return material().liquid;
            if(a==Part::air) return c.layers[where.index].drops;
            if(a==Part::skin) return zone().average(chamber(),where.index).liquid/chamber().part[where.index].area;
            break;
        case Field::bound: if(surface) return c.bound; break;
        case Field::water:
            if(surface || a==Part::water) return ice.water;
            if(a==Part::skin) return zone().average(chamber(),where.index).ice/chamber().part[where.index].area/densityIce;
            break;
        case Field::dry: if(surface || a==Part::dry) return ice.dry; break;
        case Field::buried:
            if(where.globe) return c.strata.ice()/densityIce;
            if(soilHere || (surface && ice.water+ice.dry==0.)) return material().ice()/densityIce;
            break;
        case Field::conductivity:
            if(a==Part::rock) return thermal::stone[where.index].k;
            if(soilHere) return profile.medium.conductivity[bed()];
            if(where.frozen()) return a==Part::dry ? .56 : 2.4;
            break;
        case Field::flow:
            if(where.frozen() || (surface && ice.dry+ice.water>0.)) return frozenSample(true);
            if(soilHere || surface) return profile.heat(rockDepth());
            break;
        case Field::solar:
            if(surface) return radiation().absorbed;
            if(a==Part::skin)
                return env.state.caves[where.caveId].light[where.room*cave::faces+where.index]/
                       chamber().part[where.index].area;
            break;
        case Field::infrared:
            if(surface || a==Part::skin) return ir::emissivity*ir::flux(temperature());
            break;
        case Field::clouds:
            if(surface) return optics::depth(c);
            if(a==Part::air) return optics::depth(c.layers[where.index]);
            break;
        case Field::balance:
            if(surface) return where.globe ? radiation().net : radiation().surface;
            if(a==Part::air) return radiation().layer[where.index];
            break;
        case Field::wind:
            if(exterior) return c.wind[windLayer()].speed();
            break;
        default: break;
        }
        return missing;
    }
};
} // namespace mars::probe
