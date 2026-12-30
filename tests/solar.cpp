// Optional long experiment. Run from repository root with multiplier
// 1, 2, 3 or 5 and 0 for hourly integration or 1 for the seasonal path.
// A final optional filename receives a CSV including radiation and step counts.
#include "../src/platform/resources.hpp"
#include "../src/sim/core/world.hpp"
#include <cassert>
#include <cstdio>
#include <cstdlib>
#include <fstream>
#include <iomanip>
using namespace mars;
int main(int argc,char** argv) {
    if((argc!=3 && argc!=4) || !loadPlanet()) return 1;
    const int factor=std::atoi(argv[1]);
    const bool fast=std::atoi(argv[2])!=0;
    if(factor!=1 && factor!=2 && factor!=3 && factor!=5) return 2;
    std::ofstream output;
    if(argc==4) {
        output.open(argv[3]);
        if(!output) return 4;
        output<<"sun_factor,mode,sol,pressure_Pa,air_kg,vapor_kg,cloud_kg,drops_kg,"
              <<"liquid_surface_kg,liquid_beds_kg,liquid_caves_kg,ice_kg,ice_n_kg,ice_s_kg,"
              <<"dry_n_kg,dry_s_kg,skin_min_K,skin_max_K,ice_peak_K,film_peak_kg_m2,"
              <<"point_pressure_Pa,point_ground_K,point_ice_K,point_liquid_kg_m2,energy_gap_W_m2,"
              <<"h2o_relative,co2_relative,CO2_kg,N2_kg,Ar_kg,O2_kg,CO_kg,H2O_kg,H2_kg,CH4_kg,"
              <<"NH3_kg,O3_kg,SO2_kg,bound_kg,bed_ice_kg,bed_gas_kg,cave_frost_kg,cave_vapor_kg,"
              <<"escape_kg,incoming_W,absorbed_W,outgoing_W,reflected_W,air_absorption_W,"
              <<"ground_absorption_W,net_W_m2,grouped_steps,hourly_steps,flux_time_s\n"
              <<std::setprecision(12);
    }
    unsigned grouped=0,detailed=0;
    World w;
    auto& climate=w.climate;
    const auto initial=climate.budget();
    climate.illumination=factor;
    const int point=cellIndex(349.5*deg,76.5*deg);
    double maxIce=0.,maxLiquid=0.;
    for(int sol:{1,3,10,30,100,103}) {
        if(sol==103) climate.illumination=1.;
        const auto end=uint64_t(round(sol*solSeconds/6.));
        while(w.ticks<end) {
            if(w.integratePart(end-w.ticks,fast)>600) ++grouped; else ++detailed;
            for(const auto& c:climate.cells) {
                if(c.waterDepth()>0. && c.frost.water.t[0]>maxIce) {
                    maxIce=c.frost.water.t[0];
                    if(maxIce>water::triple+.001) {
                        std::printf("Ice diagnostic sol %.8g cell %d profile %.10g K H2O %.12g + %.12g film %.12g ground %.9g Pa %.9g\n",
                            w.seconds()/solSeconds,int(&c-climate.cells.data()),maxIce,c.ice,c.sheetMass(),
                            c.liquid,c.ground,Mixture(c.gas).pressure());
                    }
                }
                maxLiquid=std::max(maxLiquid,c.liquid);
            }
        }
        const auto b=climate.budget();
        const auto& c=climate.cells[point];
        const auto& p=climate.archive.recent.last();
        double hottest=0.,coldest=INFINITY;
        for(int i=0;i<cellCount;++i) {
            const auto& cell=climate.cells[i];
            if(!cell.valid()) {
                std::printf("Invalid cell %d soil %.9g gas %.9g water %.9g K %.9g subsoil %d base %d\n",
                    i,cell.ground,cell.air,cell.liquid,cell.poolT,cell.strata.valid(),cell.validBase());
                return 3;
            }
            hottest=std::max(hottest,cell.skinT());
            coldest=std::min(coldest,cell.skinT());
        }
        const double residual=p[stats::Residual]/(planetArea*p[stats::Time]);
        std::printf("Sun x%d %s sol %d P %.6f Pa air %.9g kg vapor %.8g cloud %.8g drops %.8g surface %.8g pores %.8g caves %.8g kg ice %.8g N/S %.8g %.8g dry %.8g %.8g ground %.2f..%.2f K maxTopIce %.5f K maxFilm %.8g kg/m2 target %.2f Pa rock %.4f ice %.4f K liquid %.6g kg/m2 energy %.5g W/m2 water %.5g carbon %.5g\n",
            factor,fast?"Y":"hourly",sol,b.meanPressure(),Mixture(b.gas).mass,b.gas[Vapour],b.cloud,b.cloudLiquid,b.surfaceLiquid,b.bedLiquid,b.caveLiquid,b.ice,b.waterCap[0],b.waterCap[1],b.cap[0],b.cap[1],coldest,hottest,maxIce,maxLiquid,Mixture(c.gas).pressure(),c.ground,c.frost.water.t[0],c.liquid,residual,b.water()/initial.water()-1.,b.carbon()/initial.carbon()-1.);
        std::printf("Atmosphere kg");
        for(double kg:b.gas) std::printf(" %.9g",kg);
        std::printf(" | adsorbed %.9g bed ice %.9g pore gas %.9g cave frost %.9g cave gas %.9g escape %.9g incoming %.9g absorbed %.9g outgoing %.9g W\n",b.soil,b.bedIce,b.bedVapour,b.caveIce,b.caveGas[Vapour],b.escaped,p[stats::Sunlight],p[stats::Absorbed],p[stats::Infrared]);
        std::fflush(stdout);
        if(output.is_open()) {
            output<<factor<<','<<(fast?"Y":"hourly")<<','<<sol;
            for(double value:{b.meanPressure(),Mixture(b.gas).mass,b.gas[Vapour],b.cloud,b.cloudLiquid,
                    b.surfaceLiquid,b.bedLiquid,b.caveLiquid,b.ice,b.waterCap[0],b.waterCap[1],
                    b.cap[0],b.cap[1],coldest,hottest,maxIce,maxLiquid,Mixture(c.gas).pressure(),
                    c.ground,c.frost.water.t[0],c.liquid,residual,b.water()/initial.water()-1.,
                    b.carbon()/initial.carbon()-1.}) output<<','<<value;
            for(double kg:b.gas) output<<','<<kg;
            for(double value:{b.soil,b.bedIce,b.bedVapour,b.caveIce,b.caveGas[Vapour],b.escaped,
                    p[stats::Sunlight],p[stats::Absorbed],p[stats::Infrared],p[stats::Reflected],
                    p[stats::InAir],p[stats::OnLand],p[stats::Net]}) output<<','<<value;
            output<<','<<grouped<<','<<detailed<<','<<p[stats::Time]<<std::endl;
            if(!output) return 4;
        }
        assert(fabs(b.water()/initial.water()-1.)<1.e-10);
        assert(fabs(b.carbon()/initial.carbon()-1.)<1.e-10);
        assert(fabs(residual)<.01);
        for(int i=0;i<caveCount;++i) assert(climate.caves[i].valid(cave::plans()[i]));
    }
}
