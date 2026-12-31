// FP64 equivalent-path gas opacity. Only +, - and * are needed in
// shader model 5. The host resolves the knots, ratios and path lengths.
// Each thread owns one band across all 8 layers of a column. Keep all
// interpolation and accumulation operations in CPU order.
#ifndef __cplusplus
cbuffer Sizes : register(b0) { uint count; uint3 padding; };
struct Paths { uint2 values[152]; uint rows[16]; };
StructuredBuffer<Paths> paths : register(t0);
StructuredBuffer<uint2> spectra : register(t2);
RWStructuredBuffer<uint2> depths : register(u0);
#define EXACT precise
#define SPECIES_LOOP [loop]
#define LAYERS_LOOP [unroll]
double getPath(uint id,uint k) {
    uint2 v=paths[id].values[k];
    return asdouble(v.x,v.y);
}
uint getRow(uint id,uint k) { return paths[id].rows[k]; }
double coefficient(uint row,uint band) {
    uint2 v=spectra[12*row+band];
    return asdouble(v.x,v.y);
}
void writeDepth(uint id,uint j,uint band,double q) {
    uint lo,hi;
    asuint(q,lo,hi);
    depths[96*id+12*j+band]=uint2(lo,hi);
}
#endif

double massPair(uint row,uint band,double f) {
    EXACT double result=(1.0-f)*coefficient(row,band)+f*coefficient(row+1,band);
    return result;
}
void opacityStep(uint id,uint b) {
    EXACT double sums[8];
    LAYERS_LOOP for(uint l=0;l<8;++l) sums[l]=0.0;
    SPECIES_LOOP for(uint i=0;i<8;++i) {
        uint k=12*i;
        double scale=getPath(id,k+3);
        if(scale==0.0) continue;
        uint row=getRow(id,i);
        double f=getPath(id,k),p=getPath(id,k+1),t=getPath(id,k+2);
        // 113 mass bins per pressure, 6 pressures per temperature.
        EXACT double lower=(1.0-p)*massPair(row,b,f)+p*massPair(row+113,b,f);
        EXACT double upper=(1.0-p)*massPair(row+678,b,f)+p*massPair(row+791,b,f);
        EXACT double gasLine=scale*((1.0-t)*lower+t*upper);
        LAYERS_LOOP for(uint j=0;j<8;++j)
            sums[j]+=getPath(id,k+4+j)*gasLine;
    }
    LAYERS_LOOP for(uint layer=0;layer<8;++layer) {
        uint base=96+7*layer;
        double ratio=getPath(id,base);
        uint row0=getRow(id,layer+8);
        SPECIES_LOOP for(uint q=0;q<6;++q) {
            double path=getPath(id,base+q+1);
            if(path==0.0) continue;
            sums[layer]+=path*massPair(row0+q*6,b,ratio);
        }
        writeDepth(id,layer,b,sums[layer]);
    }
}
#ifndef __cplusplus
[numthreads(64,1,1)]
void main(uint3 id : SV_DispatchThreadID) {
    if(id.x<12*count) opacityStep(id.x/12,id.x%12);
}
#endif
