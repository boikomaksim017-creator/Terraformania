// FP64 bits travel through uint2 so the SM5 structured-buffer stride is
// independent of vector alignment. Only double adds and multiplies are used.
cbuffer Args : register(b0) { uint count; uint3 unusedArgs; }
struct Pair { uint2 east; uint2 north; };
struct ColumnInput {
    uint2 base, cosine, sine;
    uint2 thermal[8];
    Pair v[8];
};
struct ColumnResult { uint2 phi[8]; Pair v[8]; };
StructuredBuffer<ColumnInput> columns : register(t0);
RWStructuredBuffer<ColumnResult> results : register(u0);
double unpack64(uint2 v) { return asdouble(v.x,v.y); }
uint2 pack64(double v) {
    uint lo,hi;
    asuint(v,lo,hi);
    return uint2(lo,hi);
}
[numthreads(64,1,1)]
void main(uint3 ix : SV_DispatchThreadID) {
    uint i=ix.x;
    if(i>=count-1) return;
    precise double h=unpack64(columns[i].base);
    precise double c=unpack64(columns[i].cosine);
    precise double s=unpack64(columns[i].sine);
    ColumnResult r;
    [unroll] for(uint j=0;j<8;++j) {
        precise double thermal=unpack64(columns[i].thermal[j]);
        precise double centre=unpack64(columns[count-1].v[j].east);
        precise double depth=unpack64(columns[count-1].v[j].north);
        precise double phi=h+centre*thermal;
        r.phi[j]=pack64(phi);
        h=h+depth*thermal;
        // The surface layer has already rotated and exchanged heat with
        // the rough boundary. Only the free layers still need rotation.
        if(j==0) r.v[j]=columns[i].v[j];
        else {
            precise double x=unpack64(columns[i].v[j].east);
            precise double y=unpack64(columns[i].v[j].north);
            precise double east=x*c+y*s;
            precise double north=y*c-x*s;
            r.v[j].east=pack64(east);
            r.v[j].north=pack64(north);
        }
    }
    results[i]=r;
}
