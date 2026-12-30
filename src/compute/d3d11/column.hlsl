// One thread owns one column. The portable tests include the same scalar
// kernel with a C++ binding. Windows loads this file from the executable.
#ifndef __cplusplus
cbuffer Physics : register(b0) {
    float molar,gravity,latent,gasConstant;
    float referenceK,referencePa,sigma,emissivity;
    float latentWater,bindCapacity,bindTime,waterTime;
    float tMin,tMax,triple,criticalP;
    float reservedA,reservedB,iceA,iceB;
    float iceC,iceD;
    uint steps,leading;
    uint columns;
};
struct Input {
    float gas,mass,moles,endpoint;
    float dt,slope,radiating,forcing;
    float surface,vapour,kgPerPa,cover;
    float frost,sheet,fraction,bound;
    float extraIR,conduct,reference;
    uint search;
    float beam[12];
    float offset[8],link[8],capacity[8];
    float absorb[96];
    float cloudIce[8],cloudDrops[8];
};
struct Result {
    uint interval;
    float dryT,frost,bound;
    float surface,outgoing,sensible,space;
    float heating[8];
};
StructuredBuffer<Input> inputs : register(t0);
StructuredBuffer<float> spectrum : register(t1);
RWStructuredBuffer<Result> results : register(u0);
#define CYCLE [loop]
#define EACH [unroll]
#define ARG Input
float weight(uint j) { return spectrum[j]; }
#endif

float powerIR(float t) { return sigma*t*t*t*t; }
// Ice and drops occupy the gas path. Compose their transmission with
// gas absorption without subtracting nearly equal FP32 numbers. For
// tau <= .01 the omitted term is bounded by tau^5 / 120 < 9e-13.
float cloudAbsorption(float depth) {
    if(depth<=.01f) return depth*(1.f-depth*(.5f-depth*(1.f/6.f-depth/24.f)));
    return 1.f-exp(-depth);
}
float tangent(ARG c,float t) {
    return c.dt*(c.slope+4.f*c.radiating*sigma*t*t*t);
}
float cost(ARG c,float t) {
    return c.dt*(c.slope*t+c.radiating*powerIR(t)-c.forcing);
}
float temperature(ARG c,float t,float heat) {
    CYCLE for(uint k=0;k<16;k++) {
        float change=(cost(c,t)-heat)/tangent(c,t);
        float prev=t;
        t-=change;
        if(t==prev || abs(change)<0.00001f) break;
    }
    return t;
}

float saturated(float t) {
    // Predictor for the same vapour curve as water::sat. Values outside
    // the supported range are rejected by the host before publication.
    t=clamp(t,tMin,tMax);
    if(t>=triple) {
        float x=1.f-t/tMax;
        float y=sqrt(max(0.f,x));
        return criticalP*exp(tMax/t*x*(-7.85951783f+1.84408259f*y+x*x*(-11.7866497f+
            22.6807411f*y+x*(-15.9618719f+1.80122502f*x*x*x*y))));
    }
    return exp(iceA-iceB/t+iceC*log(t)-iceD*t);
}
struct Water { float frost,bound; };
Water exchangeWater(ARG c,float t) {
    float targetMass=c.kgPerPa*saturated(t);
    Water w;
    w.frost=c.dt/(c.dt+waterTime)*(c.vapour-targetMass);
    if(w.frost<0.f) {
        float demand=-w.frost*(1.f-c.cover);
        w.frost=-min(demand,c.frost+min(c.sheet,demand*c.fraction));
    }
    float contact=c.dt*(1.f-c.cover);
    float rate=contact/(bindTime+contact);
    float uptake=rate*(bindCapacity*(c.vapour-w.frost)-c.bound*targetMass)/(targetMass+rate*bindCapacity);
    w.bound=contact>0.f ? min(rate*(bindCapacity-c.bound),uptake) : 0.f;
    return w;
}

Result columnStep(uint id) {
    Input c=inputs[id];
    Result r;
    r.interval=0;
    float moved=c.endpoint;
    if(c.search!=0) {
        float lo=min(0.f,c.endpoint),hi=max(0.f,c.endpoint);
        CYCLE for(uint j=0;j<steps;++j) {
            float m=(lo+hi)*0.5f;
            float n=(c.gas-m)/molar;
            float total=c.moles-m/molar;
            float p=total>0.f ? gravity*(c.mass-m)*n/total : 0.f;
            float t=0.f;
            if(p>0.f) t=1.f/(1.f/referenceK-gasConstant/(latent*molar)*log(p/referencePa));
            bool increase=cost(c,t)>m*latent;
            if(j<leading) r.interval=(r.interval<<1)|(increase ? 1u : 0u);
            if(increase) lo=m; else hi=m;
        }
        moved=(lo+hi)*0.5f;
    }

    // The ice, soil and sensible heat equations have already been reduced
    // to linear surface coefficients. Include thermal emission at each trial.
    r.dryT=temperature(c,c.surface,moved*latent);
    float heat=latentWater/tangent(c,r.dryT);
    Water w=exchangeWater(c,r.dryT);
    float x=0.f,residual=w.frost+w.bound,next=residual;
    float lower=min(0.f,next),upper=max(0.f,next);
    CYCLE for(uint it=0;it<48 && abs(heat*residual)>0.000001f;++it) {
        w=exchangeWater(c,r.dryT+heat*next);
        float diff=w.frost+w.bound-next;
        if(diff>0.f) lower=next; else upper=next;
        float trial=diff==residual ? next : next-diff*(next-x)/(diff-residual);
        x=next;
        residual=diff;
        next=(it<6 && trial>lower && trial<upper) ? trial : 0.5f*(lower+upper);
        if(next==x) break;
    }
    r.frost=w.frost;
    r.bound=w.bound;
    r.surface=temperature(c,r.dryT,moved*latent+(w.frost+w.bound)*latentWater);
    r.sensible=c.conduct*(r.surface-c.reference);
    r.outgoing=c.extraIR+c.radiating*powerIR(r.surface);

    // Upward radiative transfer. Use the same frozen ground spectrum as
    // Radiation::upward, then back-substitute air temperatures in order.
    float beam[12];
    float tail=1.f;
    uint idx=uint(clamp(c.surface,1.f,599.f));
    float ratio=clamp(c.surface-float(idx),0.f,1.f);
    EACH for(uint b=0;b<12;b++) {
        float f=(1.f-ratio)*weight(idx*12+b)+ratio*weight((idx+1)*12+b);
        beam[b]=(1.f-emissivity)*c.beam[b]+r.outgoing*f;
        tail-=f;
    }
    float air=r.surface;
    // FXC requires literal indices when writing an array inside Result.
    EACH for(uint layer=0;layer<8;layer++) {
        air=c.offset[layer]+c.link[layer]*air;
        idx=uint(clamp(air,1.f,599.f));
        ratio=clamp(air-float(idx),0.f,1.f);
        float receive=0.f,emit=0.f;
        float frac[12],absorptance[12];
        EACH for(uint band=0;band<12;band++) {
            frac[band]=(1.f-ratio)*weight(idx*12+band)+ratio*weight((idx+1)*12+band);
            // The final rows following 601 Planck spectra carry m²/kg.
            float depth=c.cloudIce[layer]*weight(601*12+band)
                       +c.cloudDrops[layer]*weight(602*12+band);
            float gasOnly=c.absorb[layer*12+band];
            float a=gasOnly+(1.f-gasOnly)*cloudAbsorption(depth);
            absorptance[band]=a;
            receive+=a*beam[band];
            emit+=a*frac[band];
        }
        float power=powerIR(air);
        emit*=power;
        float response=4.f*c.dt/(air*c.capacity[layer]);
        float net=(receive-emit)/(1.f+response*emit);
        float source=power*(1.f+response*net);
        EACH for(uint k=0;k<12;k++)
            beam[k]+=absorptance[k]*(source*frac[k]-beam[k]);
        r.heating[layer]=net;
    }
    r.space=tail*r.outgoing;
    EACH for(uint i=0;i<12;i++) r.space+=beam[i];
    return r;
}
#ifndef __cplusplus
[numthreads(64,1,1)]
void main(uint3 id : SV_DispatchThreadID) {
    if(id.x<columns) results[id.x]=columnStep(id.x);
}
#endif
