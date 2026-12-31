#pragma once
#include "../src/sim/core/world.hpp"
#include <iomanip>
#include <sstream>
#include <stdexcept>

namespace mars::longterm {

inline constexpr char heading[]=
    "tick,years,seasons,stage,metric,index,reference_minutes,reference,calendar,error_type,error,limit,result\n";

inline bool milestone(unsigned years) {
    return years==1 || years==5 || years==10 || years==50 || years==100;
}

// Relative to the detailed trajectory. For inventories use an absolute
// scale of 1 kg if the reference is nearly empty (also tests appearance).
inline double relative(double reference,double calendar) {
    return fabs(reference-calendar)/std::max(1.,fabs(reference));
}

struct Worst {
    int index=-1;
    double reference=0.,calendar=0.,error=-1.;
    void observe(int i,double a,double b,double delta) {
        if(!std::isfinite(delta)) throw std::runtime_error("Неконечное расхождение");
        if(delta>error) { index=i; reference=a; calendar=b; error=delta; }
    }
    void observe(int i,double a,double b) { observe(i,a,b,fabs(a-b)); }
};

inline double energyResidual(const World& world) {
    // The final fraction of an hour can be shorter than the log cadence.
    // Close the outstanding fluxes on a copy only, preserving both clocks.
    const auto& last=world.climate.archive.recent.last();
    const double scale=world.seconds()*planetArea;
    if(last[stats::Time]==world.seconds()) return last[stats::Residual]/scale;
    auto copy=world.climate;
    copy.log(world.seconds());
    return copy.archive.recent.last()[stats::Residual]/scale;
}

inline std::string compare(const World& reference,const World& calendar,const Budget& initial,
                           unsigned seasons,bool partial,unsigned minutes) {
    if(!reference.ticks || reference.ticks!=calendar.ticks)
        throw std::runtime_error("Разное время сравниваемых миров");
    const char* stage=partial ? "partial" :
        (seasons%4==0 && milestone(seasons/4) ? "milestone" : "season");
    const auto& h=reference.climate;
    const auto& y=calendar.climate;
    const auto a=h.budget(),b=y.budget();
    std::ostringstream csv;
    csv<<std::setprecision(17);
    auto row=[&](const char* name,int index,double first,double second,const char* type,
                 double error,double limit) {
        if(!std::isfinite(first) || !std::isfinite(second) || !std::isfinite(error))
            throw std::runtime_error("Неконечное значение в измерениях");
        csv<<reference.ticks<<','<<seasons/4<<','<<seasons<<','<<stage<<','<<name<<',';
        if(index>=0) csv<<index;
        csv<<','<<minutes<<','<<first<<','<<second<<','<<type<<','<<error<<',';
        if(limit<0.) csv<<",INFO\n";
        else csv<<limit<<','<<(error<=limit ? "PASS" : "FAIL")<<'\n';
    };
    auto rel=[&](const char* name,double first,double second,double limit) {
        row(name,-1,first,second,"relative",relative(first,second),limit);
    };
    auto maxDiff=[&](const char* name,const Worst& p,double limit=-1.) {
        row(name,p.index,p.reference,p.calendar,"absolute",p.error,limit);
    };
    // 30° x 30° regions. Do not dilute the active water cycle in a large
    // permanent ice sheet or let equal opposite shifts cancel globally.
    constexpr int regions=6*12;
    double refWater[regions]{},fastWater[regions]{};
    double refT=0.,fastT=0.;
    Worst skin,minimum,maximum,wind,regional,caveAir,frost;
    auto mobile=[](const Column& c) { return c.gas[Vapour]+c.haze+c.ice+c.liquid; };
    for(int i=0;i<cellCount;++i) {
        const auto& r=h.cells[i];
        const auto& s=y.cells[i];
        const double area=grid()[i].area;
        refT+=area*r.skinT()/planetArea;
        fastT+=area*s.skinT()/planetArea;
        skin.observe(i,r.skinT(),s.skinT());
        minimum.observe(i,r.minGround,s.minGround);
        maximum.observe(i,r.maxGround,s.maxGround);
        const int region=(i/gridW*6/gridH)*12+i%gridW*12/gridW;
        refWater[region]+=area*mobile(r);
        fastWater[region]+=area*mobile(s);
        for(int j=0;j<layerCount;++j) {
            const auto v=r.wind[j],w=s.wind[j];
            wind.observe(i*layerCount+j,v.speed(),w.speed(),hypot(v.east-w.east,v.north-w.north));
        }
    }
    for(int i=0;i<regions;++i)
        regional.observe(i,refWater[i],fastWater[i],relative(refWater[i],fastWater[i]));
    for(int i=0;i<caveCount;++i) {
        const auto& r=h.caves[i];
        const auto& s=y.caves[i];
        frost.observe(i,r.ice(),s.ice());
        for(int j=0;j<cave::rooms;++j)
            caveAir.observe(i*cave::rooms+j,r.zone[j].air.t,s.zone[j].air.t);
    }

    row("surface_mean_K",-1,refT,fastT,"absolute",fabs(refT-fastT),.1);
    rel("pressure_Pa",a.meanPressure(),b.meanPressure(),.001);
    rel("north_CO2_kg",a.cap[0],b.cap[0],.01);
    rel("south_CO2_kg",a.cap[1],b.cap[1],.01);
    rel("north_H2O_kg",a.waterCap[0],b.waterCap[0],.01);
    rel("south_H2O_kg",a.waterCap[1],b.waterCap[1],.01);
    row("regional_H2O_kg",regional.index,regional.reference,regional.calendar,"relative",regional.error,.02);
    rel("cave_frost_kg",a.caveIce,b.caveIce,.02);
    maxDiff("cave_air_K",caveAir,.5);
    maxDiff("local_frost_kg",frost);
    maxDiff("surface_K",skin);
    maxDiff("ground_min_K",minimum);
    maxDiff("ground_max_K",maximum);
    row("wind_m_s",wind.index,wind.reference,wind.calendar,"vector",wind.error,-1.);
    // Conservation is tested against the initial ledger independently.
    auto drift=[&](const char* name,double initialMass,double first,double second) {
        row(name,-1,first,second,"max_drift",std::max(relative(initialMass,first),relative(initialMass,second)),1.e-10);
    };
    drift("total_H2O_kg",initial.water(),a.water(),b.water());
    drift("total_CO2_kg",initial.carbon(),a.carbon(),b.carbon());
    const double e=energyResidual(reference),f=energyResidual(calendar);
    row("energy_W_m2",-1,e,f,"max_abs",std::max(fabs(e),fabs(f)),.01);
    return csv.str();
}
} // namespace mars::longterm
