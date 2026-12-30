// Device view of the existing simulation packets, with no host library
// dependencies. One uint32 or float per word, including explicit padding.
#ifdef __CUDACC_RTC__
namespace mars::down {
struct Constants { unsigned columns; float sigma,padding[2]; };
struct Input { float dt,t[8],cap[8],absorb[96]; };
struct Result { float beam[12],heating[8]; };
}
namespace mars::co2 {
struct Constants {
    float molar,gravity,latent,gasConstant;
    float referenceK,referencePa,sigma,emissivity;
    float latentWater,bindCapacity,bindTime,waterTime;
    float tMin,tMax,triple,criticalP;
    float reservedA,reservedB,iceA,iceB;
    float iceC,iceD;
    unsigned steps,leading,columns,padding[3];
};
struct Result {
    unsigned interval;
    float dryT,frost,bound;
    float surface,outgoing,sensible,space;
    float heating[8];
};
}
namespace mars::thermalgpu {
struct Quad { float x,y,z,w; };
struct Constants {
    unsigned columns;
    float gravity,sigma,emissivity;
    float iceDensity,iceCp,dryCv,waterCp;
    float triple,tripleP,fusion,sublimation;
    float coldLimit,critical,criticalP,extra;
    float iceA,iceB,iceC,iceD;
    float gasConstant,shear,mixingSlope,mixingLimit;
    Quad faces[7],node[37],material[20],shape[20],edges[12];
};
struct Input {
    float dt,lowAir,down,shortwave;
    float ground,airCap,pressure,vapour;
    float baseMolesKg,uncovered,liquid,pool;
    float height,dryHeight,share,patch;
    float bedHeat,iceLight;
    float area[4],cv[12],conductivity[12];
    float skin[20],core[20],ice[12];
    float layerT[7],mass[7],molar[8],gasCp[7];
};
struct Result {
    float soil[37],mantle[18],rocks[20],glacier,water,flow[7];
};
}
namespace mars::horizontal {
struct Input { float potential,rate,temperature[8]; };
struct Result { float potential,factor,inverse,cooling[8]; };
}
#else
#include "../../sim/step/downward.hpp"
#include "../../sim/step/thermal_gpu.hpp"
#include "../../sim/step/horizontal.hpp"
#endif
namespace mars {
static_assert(sizeof(down::Constants)==16 && sizeof(down::Input)==452 && sizeof(down::Result)==80);
static_assert(sizeof(co2::Constants)==112 && sizeof(co2::Result)==64);
static_assert(sizeof(thermalgpu::Constants)==1632 && sizeof(thermalgpu::Input)==508 && sizeof(thermalgpu::Result)==336);
static_assert(sizeof(horizontal::Input)==40 && sizeof(horizontal::Result)==44);
}
