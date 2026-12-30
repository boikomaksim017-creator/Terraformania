// Top of atmosphere to ground. The optical depth is frozen for both sweeps.
#ifndef __cplusplus
cbuffer Physics : register(b0) { uint columns; float sigma; };
struct Input { float dt,t[8],cap[8],absorb[96]; };
struct Result { float beam[12],heating[8]; };
StructuredBuffer<Input> inputs : register(t0);
StructuredBuffer<float> planck : register(t1);
RWStructuredBuffer<Result> results : register(u0);
#define EACH [unroll]
float weight(uint j) { return planck[j]; }
#endif
Result downwardStep(uint id) {
    Input c=inputs[id];
    Result r;
    EACH for(uint k=0;k<12;k++) r.beam[k]=0.f;
    EACH for(uint layer=0;layer<8;layer++) {
        uint j=7-layer;
        float t=c.t[j];
        uint idx=uint(clamp(t,1.f,599.f));
        float ratio=clamp(t-float(idx),0.f,1.f);
        float receive=0.f,emit=0.f;
        float frac[12];
        EACH for(uint b=0;b<12;b++) {
            frac[b]=(1.f-ratio)*weight(idx*12+b)+ratio*weight((idx+1)*12+b);
            float a=c.absorb[j*12+b];
            receive+=a*r.beam[b];
            emit+=a*frac[b];
        }
        float power=sigma*t*t*t*t;
        emit*=power;
        float response=4.f*c.dt/(t*c.cap[j]);
        float net=(receive-emit)/(1.f+response*emit);
        float source=power*(1.f+response*net);
        EACH for(uint band=0;band<12;band++)
            r.beam[band]+=c.absorb[j*12+band]*(source*frac[band]-r.beam[band]);
        r.heating[j]=net;
    }
    return r;
}
#ifndef __cplusplus
[numthreads(64,1,1)]
void main(uint3 id : SV_DispatchThreadID) {
    if(id.x<columns) results[id.x]=downwardStep(id.x);
}
#endif
