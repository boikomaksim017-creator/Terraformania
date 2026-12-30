#pragma once
#include "../atmosphere/radiation.hpp"
#include "../atmosphere/vertical.hpp"

namespace mars::thermalgpu {
// Packed arrays in a StructuredBuffer. Material constants, node geometry
// and ice coordinates are shared by all columns in the dispatch.
constexpr unsigned bodies=thermal::types*thermal::sizes;
static_assert(layerCount==8 && bodies==20 && soil::n==37 && soil::beds==12);
struct Quad { float x,y,z,w; };
struct Constants {
    uint32_t columns;
    float gravity,sigma,emissivity;
    float iceDensity,iceCp,dryCv,waterCp;
    float triple,tripleP,fusion,sublimation;
    float coldLimit,critical,criticalP,extra;
    float iceA,iceB,iceC,iceD;
    float gasConstant,shear,mixingSlope,mixingLimit;
    Quad faces[layerCount-1];
    Quad node[soil::n],material[bodies],shape[bodies],edges[12];
};
inline Constants constants(unsigned count) {
    Constants k{};
    k.columns=count;
    k.gravity=float(mars::gravity);
    k.sigma=float(ir::sigma);
    k.emissivity=float(ir::emissivity);
    k.iceDensity=float(densityIce);
    k.iceCp=float(soil::waterCp);
    k.dryCv=float(densityCO2*gases[CO2].cp);
    k.waterCp=float(water::cp);
    k.triple=float(water::triple);
    k.tripleP=float(water::pt);
    k.fusion=float(water::fusion);
    k.sublimation=float(water::sublimation);
    k.coldLimit=float(water::coldLimit);
    k.critical=float(water::critical);
    k.criticalP=float(water::pc);
    k.extra=float(water::extra);
    k.iceA=float(water::iceA);
    k.iceB=float(water::iceB);
    k.iceC=float(water::iceC);
    k.iceD=float(water::iceD);
    k.gasConstant=float(mars::gasConstant);
    k.shear=float(vertical::shear);
    k.mixingSlope=float(vertical::mixingSlope);
    k.mixingLimit=float(vertical::mixingLimit);
    for(int j=1;j<layerCount;++j)
        k.faces[j-1]={float(sigmaGrid.logStep[j]),float(-log(sigmaGrid.edge[j])),
                      float(sigmaGrid.edge[j]),float(sigmaGrid.part[j-1])};
    for(int i=1;i<=soil::n;++i) {
        const int a=soil::indexByNode[i-1],b=soil::indexByNode[i];
        k.node[i-1]={float(a),float(b),float(1./(soil::z[i]-soil::z[i-1])),float(soil::dz(i))};
    }
    for(unsigned i=0;i<bodies;++i) {
        const auto& b=thermal::catalogue[i];
        const auto& g=b.shape;
        k.material[i]={float(b.heatCapacity()/g.footprint),float(b.resistance()),
                       float(1.-b.material.albedo),float(b.material.emissivity)};
        k.shape[i]={float(g.depth),float(g.contact/g.footprint),float(g.exposed/g.footprint),
                    float(thermal::share[i%thermal::sizes])};
    }
    for(int i=1;i<12;++i) {
        const double z=.002*double(1u<<(2*(i-1)));
        k.edges[i]={float(z),float(z*12/i),float(z*6/i),0.f};
    }
    return k;
}
struct Input {
    float dt,lowAir,down,shortwave;
    float ground,airCap,pressure,vapour;
    float baseMolesKg,uncovered,liquid,pool;
    float height,dryHeight,share,patch;
    float bedHeat,iceLight;
    float area[thermal::types],cv[soil::beds],conductivity[soil::beds];
    float skin[bodies],core[bodies],ice[12];
    float layerT[layerCount-1],mass[layerCount-1],molar[layerCount],gasCp[layerCount-1];
};
struct Result {
    float soil[mars::soil::n],mantle[18],rocks[bodies],glacier,water,flow[layerCount-1];
    bool valid() const {
        for(float x:soil) if(!(x>0.f && std::isfinite(x))) return false;
        for(float x:mantle) if(!(x>=0.f && x<=1.00001f)) return false;
        for(float x:rocks) if(!(x>0.f && x<2000.f)) return false;
        for(float x:flow) if(!(x>=0.f && std::isfinite(x))) return false;
        return glacier>=0.f && glacier<2000.f && std::isfinite(water);
    }
};
static_assert(sizeof(Constants)==(6+7+37+20+20+12)*16 && sizeof(Input)==127*4 && sizeof(Result)==84*4);

inline void pack(const Column& c,double solarFlux,double dt,const soil::Medium& medium,Input& v) {
    v.dt=float(dt);
    v.lowAir=float(c.layers.front().temperature);
    v.down=0.f; // supplied by the downward radiation stage
    v.shortwave=float(.93*solarFlux);
    v.ground=float(c.ground);
    v.airCap=float(c.layers.front().capacity());
    v.pressure=float(Mixture(c.gas).pressure());
    v.vapour=float(c.layers.front().gas[Vapour]);
    v.baseMolesKg=float(Mixture(c.layers.front().gas).moles*gases[Vapour].molar);
    v.uncovered=float(1.-c.dryCover());
    v.liquid=float(c.liquid);
    v.pool=float(c.poolT);
    v.height=float(c.waterDepth());
    v.dryHeight=float(c.dry/densityCO2);
    v.share=v.patch=v.iceLight=0.f;
    if(c.sheetMass()>0. && c.fraction>0. && c.dry==0.) {
        const auto stones=c.footprint();
        const double share=c.meltArea();
        v.share=float(share);
        v.patch=float(share*(1.-stones.area));
        const double light=.93*solarFlux*std::max(0.,1.-c.albedo(stones)-stones.absorptance);
        v.iceLight=float(light*(.49*share)/(.49*share+.78*(1.-share)));
    }
    v.bedHeat=float(medium.heat[0]);
    for(int i=0;i<thermal::types;++i) v.area[i]=float(c.strata.exposure*c.composition[i]);
    for(int j=0;j<soil::beds;++j) {
        const int i=soil::first[j];
        v.cv[j]=float(medium.heat[i]/soil::dz(i));
        v.conductivity[j]=float(medium.conductivity[j]);
    }
    for(unsigned i=0;i<bodies;++i) {
        v.skin[i]=float(c.stones.items[i].skin);
        v.core[i]=float(c.stones.items[i].core);
    }
    for(int i=0;i<12;++i) v.ice[i]=float(c.frost.water.t[i]);
    for(int j=0;j<layerCount;++j) {
        const Mixture mix(c.layers[j].gas);
        v.molar[j]=float(mix.molar());
        if(j) v.layerT[j-1]=float(c.layers[j].temperature);
        if(j+1<layerCount) {
            v.mass[j]=float(mix.mass);
            v.gasCp[j]=float(mix.capacity/mix.mass);
        }
    }
}
inline void pack(const Column& c,double solarFlux,double dt,double inertia,Input& v) {
    pack(c,solarFlux,dt,c.medium(inertia),v);
}
} // namespace mars::thermalgpu
