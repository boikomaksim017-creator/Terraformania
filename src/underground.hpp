#pragma once
#include "grid.hpp"
#include "geology.hpp"

namespace mars::soil {
static_assert(waterCp==gases[Vapour].cp && rhoIce==densityIce);
// Cold start only. Regional envelopes are priors, not radar pixels.
// The fine relief and TES observations are sampled in the planet frame.
inline void initialise(Column& c,const Site& s) {
    auto& g=c.strata;
    const auto rock=Outcrop::at(s.normal);
    const double lon=s.normal.longitude(),lat=s.normal.latitude();
    auto field=[&](double phase) {
        return .5+.27*sin(9.*lon*cos(lat)+phase)*cos(14.*lat)+.23*sin(21.*lat+phase)*cos(6.*lon);
    };
    auto province=[&](double east,double north,double w,double h) {
        const double x=remainder(lon/deg-east,360.)/w,y=(lat/deg-north)/h;
        return smooth(1.-x*x-y*y);
    };
    const double radar=std::max(province(105.,46.,22.,11.),province(190.,47.,31.,16.));
    const double cold=smooth((fabs(lat/deg)-39.+9.*(field(2.)-.5))/22.);
    const double cover=.025+.04*field(1.)+1.6*(1.-cold)*(1.-cold);
    const double roof=1.+9.*field(3.),base=roof+80.+90.*field(7.);
    const double dust=1.-smooth((s.inertia-60.)/325.);
    const double exposed=1.-c.fraction;
    g.stone=c.ground;
    g.exposure=.045*rock.exposure;
    for(int j=0;j<beds;++j) {
        auto& b=g.bed[j];
        const double top=face(first[j]),bottom=face(first[j+1]),depth=.5*(top+bottom);
        const double v=field(3.6*j);
        const double hard=1.-exp(-depth/(1.+5.*v));
        const double bedsFraction=(.08+.65*rock.sedimentary+.24*v)*(1.-.85*rock.volcanic);
        const double sand=.16+.55*(1.-dust);
        const double fines=(.16+.68*dust)*exp(-depth/.21);
        const double part[]={(1.-hard)*fines,(1.-hard)*(1.-fines)*sand,(1.-hard)*(1.-fines)*(1.-sand),
                             hard*(1.-bedsFraction),hard*bedsFraction};
        const double overlap=std::max(0.,std::min(base,bottom)-std::max(roof,top));
        const double slab=exposed*radar*(.57+.26*v)*overlap;
        b.lens=rhoIce*slab;
        for(int m=0;m<grains;++m) b.kg[m]=(width(j)-slab)*part[m]*mineral[m].density*mineral[m].packing;
        const double buried=saturate((bottom-cover)/width(j));
        b.pore=rhoIce*b.empty(width(j))*exposed*buried*cold*(.45+.49*v)/(1.+depth/12.);
    }
    const auto& skin=g.bed[0];
    g.calibration=width(0)/(skin.capacity()*skin.matrixK(width(0)));
}

// One regional array of representative stones. Its radiating footprint
// replaces the same area of ground in both short- and long-wave budgets.
struct Object {
    double t,capacity,area;
    double step(Reservoir ground,Reservoir air,double rockK,double airK,double incoming,double dt) {
        const double k=ground.reduced(rockK,dt),h=air.reduced(airK,dt);
        const double input=area*incoming+k*(ground.t-t)+h*(air.t-t);
        double next=t;
        for(int i=0;i<12;++i) {
            const double cost=(capacity/dt+k+h)*(next-t)+area*ir::emissivity*ir::flux(next)-input;
            const double change=cost/(capacity/dt+k+h+area*4.*ir::emissivity*ir::sigma*next*next*next);
            next-=change;
            if(fabs(change)<1.e-10) break;
        }
        t=next;
        ground.t+=dt*k*(t-ground.t)/ground.capacity;
        air.t+=dt*h*(t-air.t)/air.capacity;
        return area*ir::emissivity*ir::flux(next);
    }
};
inline double stones(Column& c,const Medium& m,double incoming,double h,double dt) {
    auto& low=c.layers.front();
    auto& g=c.strata;
    const double f=g.exposure;
    Object rocks{g.stone,f*.07*mineral[Basalt].density*mineral[Basalt].cp,f};
    const double emitted=rocks.step({c.ground,m.heat[0]},{low.temperature,Mixture(low.gas).capacity},
                                f*m.conductivity[0]/.035,f*h,incoming,dt);
    g.stone=rocks.t;
    return emitted;
}

// Equal-volume exchange, powered by an intercepted share of local insolation.
// The exponential integrates repeat passes without ever overdrawing either bed.
constexpr double collector=.05,cutting=50000.; // area fraction, J/kg
inline void excavate(Column& c,int j,double joules) {
    auto& g=c.strata;
    Bed& a=g.bed[j]; Bed& b=g.bed[j+1];
    const double ha=width(j),hb=width(j+1),rise=gravity*.5*(ha+hb);
    const double ra=a.mass()/ha,rb=b.mass()/hb;
    const double volume=joules/(cutting*(ra+rb)+rise*rb);
    const double inv=1./ha+1./hb;
    const double swapped=-expm1(-volume*inv)/inv,fa=swapped/ha,fb=swapped/hb;
    const double ca=a.capacity(),cb=b.capacity(),ta=c.meanBed(j),tb=c.meanBed(j+1);
    auto move=[&](double& x,double& y) {
        const double delta=fb*y-fa*x;
        x+=delta; y-=delta;
    };
    for(int m=0;m<grains;++m) move(a.kg[m],b.kg[m]);
    move(a.pore,b.pore); move(a.lens,b.lens); move(a.vapour,b.vapour);
    const double heat=.5*(joules-swapped*(rb-ra)*rise);
    const double afterA=a.capacity(),afterB=b.capacity();
    for(int i=first[j];i<first[j+1];++i) c.node(i)+=(fb*cb*(tb-c.node(i))+heat)/afterA;
    for(int i=first[j+1];i<first[j+2];++i) c.node(i)+=(fa*ca*(ta-c.node(i))+heat)/afterB;
    g.work+=joules;
}
inline double drive(Column& c,double solar,double dt) {
    const auto mask=c.strata.drive;
    if(!mask || solar<=0.) return 0.;
    int motors=0;
    for(auto bits=mask;bits;bits>>=1) motors+=int(bits&1u);
    for(int j=0;j<beds-1;++j)
        if(mask&(1u<<j)) excavate(c,j,solar*collector*dt/motors);
    return solar*collector;
}
} // namespace mars::soil
