// Hydrostatic receiving weights and horizontal donor heat. The CPU
// normalizes over the entire planet after all tiles have completed.
#ifndef __cplusplus
cbuffer Horizontal : register(b0) { uint columns; };
struct Input {
    float potential,rate;
    float temperature[8];
};
struct Result {
    float potential,factor,inverse;
    float cooling[8];
};
StructuredBuffer<Input> inputs : register(t0);
RWStructuredBuffer<Result> results : register(u0);
#define UNROLL_LAYERS [unroll]
#endif

Result horizontalStep(uint id) {
    Input v=inputs[id];
    Result r;
    r.potential=v.potential;
    r.factor=exp(v.potential);
    r.inverse=exp(-v.potential);
    UNROLL_LAYERS for(uint j=0;j<8;++j)
        r.cooling[j]=v.rate*v.temperature[j];
    return r;
}

#ifndef __cplusplus
[numthreads(64,1,1)]
void main(uint3 id : SV_DispatchThreadID) {
    if(id.x<columns) results[id.x]=horizontalStep(id.x);
}
#endif
