// Device factorization and nonlinear predictions for one column. No stocks
// are written here. The host checks each pivot and the actual heat/mass
// balances in FP64, including cave fluxes, excavation and phase changes.
#ifndef __cplusplus
cbuffer Count : register(b1) { uint columns; };
cbuffer Constants : register(b0) {
    uint reservedCount;
    float gravity,sigma,emissivity;
    float iceDensity,iceCp,dryCv,waterCp;
    float triple,tripleP,fusion,sublimation;
    float coldLimit,critical,criticalP,extra;
    float iceA,iceB,iceC,iceD;
    float gasConstant,shear,mixingSlope,mixingLimit;
    float4 faces[7];
    float4 node[37],material[20],shape[20],edges[12];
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
StructuredBuffer<Input> inputs : register(t0);
RWStructuredBuffer<Result> results : register(u0);
#define CYCLE [loop]
#define EACH [unroll]
#define ARG Input
#endif

float reduced(float k,float dt,float cap) { return k/(1.f+dt*k/cap); }
float balance(float t,float slope,float rhs,float radiation) {
    CYCLE for(int j=0;j<12;++j) {
        float b=radiation*t*t*t;
        float delta=((slope+b)*t-rhs)/(slope+4.f*b);
        t-=delta;
        if(abs(delta)<.00003f) break;
    }
    return t;
}
float saturation(float t) {
    // Colder ice contributes negligible pressure at FP32 precision.
    if(t<coldLimit) return 0.f;
    if(t<triple) return exp(iceA-iceB/t+iceC*log(t)-iceD*t);
    if(t>=critical) return 1.e28f;
    float x=1.f-t/critical,y=sqrt(max(0.f,x));
    return criticalP*exp(critical/t*x*(-7.85951783f+1.84408259f*y+x*x*(-11.7866497f+
           22.6807411f*y+x*(-15.9618719f+1.80122502f*x*x*x*y))));
}

// Positive q deposits water. Invert the ice/liquid enthalpy at the new
// pressure, then compare vapour and saturation pressures at that state.
float massResidual(ARG c,float air,float total,float cap,float heat,float rate,float q) {
    float p=c.pressure-gravity*q;
    float partial=p*(c.vapour-q)/max(1.e-30f,c.baseMolesKg-q);
    float extraCap=max(0.f,q)*iceCp;
    float energy=heat+sublimation*q+extraCap*(air-triple);
    float capacity=cap+extraCap;
    float melting=-7.42e-8f*(p-tripleP);
    float liquid=p<tripleP ? 0.f :
        clamp((energy-capacity*melting)/(fusion+extra*melting),0.f,total+q);
    float t=triple+(energy-fusion*liquid)/(capacity+extra*liquid);
    float sat=saturation(t);
    float diff=rate*(partial-sat)-q;
    return sat>p ? min(diff,rate*(p-sat)) : diff;
}

float phaseTransfer(ARG c,float air,float total,float cap,float heat,float area) {
    if(cap<=0.f || total<=0.f || c.pressure<=0.f) return 0.f;
    float rate=c.dt/6000.f*c.baseMolesKg/c.pressure*area*c.uncovered;
    float f=massResidual(c,air,total,cap,heat,rate,0.f);
    float lo=f<0.f ? -total : 0.f,hi=f>0.f ? c.vapour : 0.f;
    float q=clamp(f,lo,hi),old=0.f;
    CYCLE for(int i=0;i<20;++i) {
        float r=massResidual(c,air,total,cap,heat,rate,q);
        if(r==0.f || (q==lo && r<=0.f) || (q==hi && r>=0.f)) break;
        if(r>0.f) lo=q; else hi=q;
        float next=q;
        if(i<8 && r!=f) next=q-r*(q-old)/(r-f);
        if(!(next>lo && next<hi)) next=.5f*(lo+hi);
        if(next==q) break;
        old=q; f=r; q=next;
    }
    return q;
}

Result thermalStep(uint id) {
    Input c=inputs[id];
    Result r;
    // Reverse elimination on the real nonuniform depth grid. Harmonic
    // conductivity joins the two half intervals at a bed boundary.
    float cv[12],conductivity[12];
    EACH for(int i=0;i<12;++i) {
        cv[i]=c.cv[i];
        conductivity[i]=c.conductivity[i];
    }
    float load=0.f;
    EACH for(int i=36;i>=0;--i) {
        float4 row=node[i];
        float a=conductivity[int(row.x)],b=conductivity[int(row.y)];
        float k=(row.x==row.y ? a : 2.f/(1.f/a+1.f/b))*row.z;
        float storage=cv[int(row.y)]*row.w/c.dt;
        r.soil[i]=1.f/(storage+load+k);
        load=k*r.soil[i]*(storage+load);
    }
    // Rock skins share a finite ground and lower air reservoir. Body
    // pairs exchange heat only after both skins have been solved.
    float ground=c.ground,air=c.lowAir;
    float lower=.56f*sqrt(c.pressure/610.f);
    EACH for(int i=0;i<20;++i) {
        float4 m=material[i],g=shape[i];
        float area=c.area[i/5]*g.w;
        r.rocks[i]=c.skin[i];
        if(area>0.f) {
            float exposed=max(0.f,1.f-(c.height+c.dryHeight)/g.x);
            float bedK=1.f/(m.y+.5f*g.x/c.conductivity[0]);
            float bed=reduced(bedK*area*g.y,c.dt,c.bedHeat);
            float gas=reduced(lower*area*g.z*exposed,c.dt,c.airCap);
            float inner=reduced(area/m.y,c.dt,.75f*m.x*area);
            float storage=.25f*m.x*area/c.dt;
            float rhs=storage*c.skin[i]+bed*ground+gas*air+inner*c.core[i]+
                      area*exposed*(m.z*c.shortwave+m.w*c.down);
            float t=balance(c.skin[i],storage+bed+gas+inner,rhs,area*exposed*m.w*sigma);
            r.rocks[i]=t;
            ground+=c.dt*bed*(t-ground)/c.bedHeat;
            air+=c.dt*gas*(t-air)/c.airCap;
        }
    }

    // Exposed glaciers have a separate radiating skin and a finite basal
    // contact. Frost uses the load already computed for the soil column.
    bool separate=c.patch>0.f;
    float area=separate ? c.share : 1.f;
    float source=0.f,offset[12],thickness[12];
    float bottom=c.height,basal=0.f;
    EACH for(int j=11;j>=0;--j) {
        float top=j==0 ? 0.f : c.height*edges[j].x/(c.height+edges[j].y);
        float dz=bottom-top;
        thickness[j]=dz;
        float transfer=separate ? 2.4f*c.patch*c.patch : 2.4f;
        if(j==11 && separate) {
            load=reduced(transfer/dz,c.dt,c.bedHeat);
            source=load*ground;
            basal=load;
        }
        float storage=dz*iceDensity*iceCp/c.dt;
        float resistance=dz/transfer;
        float scale=1.f/(1.f+resistance*(storage+load));
        load=(load+storage)*scale;
        source=(source+storage*c.ice[j])*scale;
        offset[j]=source*resistance;
        r.mantle[11-j]=scale;
        bottom=top;
    }
    r.glacier=0.f;
    float skin=ground;
    if(separate) {
        float gas=reduced(lower*c.patch,c.dt,c.airCap);
        float film=c.liquid*waterCp/c.dt;
        float rhs=c.iceLight+c.patch*emissivity*c.down+source+gas*air+film*c.pool;
        skin=balance(c.ice[0],load+gas+film,rhs,c.patch*emissivity*sigma);
        r.glacier=skin;
        air+=c.dt*gas*(skin-air)/c.airCap;
    }

    // Return the active mantle pivots in exactly IceStep::add order.
    bottom=c.dryHeight;
    EACH for(int j=5;j>=0;--j) {
        float top=j==0 ? 0.f : c.dryHeight*edges[j].x/(c.dryHeight+edges[j].z);
        float dz=bottom-top;
        float storage=dz*dryCv/c.dt;
        float scale=1.f/(1.f+dz/.56f*(storage+load));
        load=(load+storage)*scale;
        if(c.height<=0.f) r.mantle[5-j]=scale;
        r.mantle[17-j]=scale;
        bottom=top;
    }

    r.water=0.f;
    if(separate || c.liquid>0.f || (c.height>0.f && ground>=triple)) {
        float cap=separate ? 0.f : c.bedHeat;
        float heat=cap*(ground-triple)+c.liquid*waterCp*((separate ? skin : c.pool)-triple);
        float penetration=area*sqrt(2.4f*c.dt/(iceDensity*iceCp));
        float depth=0.f;
        EACH for(int j=0;j<12;++j) {
            skin=separate ? offset[j]+r.mantle[11-j]*skin : c.ice[j];
            if(depth<penetration) {
                heat+=thickness[j]*iceDensity*iceCp*(skin-triple);
                depth+=thickness[j];
            }
        }
        float total=depth*iceDensity+c.liquid;
        r.water=phaseTransfer(c,air,total,cap+total*iceCp,heat+c.liquid*fusion,area);
        if(separate) ground+=c.dt*basal*(skin-ground)/c.bedHeat;
    }

    // Seven faces between the hydrostatic layers. Use the same dry
    // displacement and predicted ground contact as vertical::Transport.
    float coupling=lower*(1.f-c.share)*c.dt;
    float below=(air*c.airCap+coupling*ground)/(c.airCap+coupling);
    EACH for(int j=0;j<7;++j) {
        float4 face=faces[j];
        float above=c.layerT[j];
        float ratio=exp(-gasConstant*face.x/(c.molar[j]*c.gasCp[j]));
        float h=gasConstant*.5f*(below/c.molar[j]+above/c.molar[j+1])/gravity;
        float dz=h*face.x;
        float lengthScale=mixingSlope*h*face.y;
        float mixing=lengthScale/(1.f+lengthScale/mixingLimit);
        float buoyancy=gravity*(ratio*below*c.molar[j+1]/(above*c.molar[j])-1.f);
        float frequency2=-buoyancy/dz;
        float background=shear*mixing/(1.f+max(0.f,frequency2)*mixing*mixing/(shear*shear));
        float convection=mixing*mixing*sqrt(max(0.f,-frequency2));
        float density=c.mass[j]*face.z/(h*face.w);
        r.flow[j]=c.dt*(background+convection)*density/dz;
        below=above;
    }
    return r;
}
#ifndef __cplusplus
[numthreads(64,1,1)]
void main(uint3 id : SV_DispatchThreadID) {
    if(id.x<columns) results[id.x]=thermalStep(id.x);
}
#endif
