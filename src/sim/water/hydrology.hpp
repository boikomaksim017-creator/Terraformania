#pragma once
#include "../ice/ice_heat.hpp"
#include "../atmosphere/radiation.hpp"

namespace mars::hydro {
// Separate solar, infrared and sensible budgets over the ice sheet.
// The contact at the base sees finite rock, not an infinite thermostat.
// Areas are measured per m² of the horizontal climate cell.
inline double glacier(Column& c,double area,double input,double h,double rockCapacity,double dt) {
    auto& ice=c.frost.water;
    auto& gas=c.layers[0];
    const double height=c.waterDepth();
    const double basal=2.4*area*area/(height-thermal::Wet::edge(11,height));
    const double bed=soil::Reservoir{c.ground,rockCapacity}.reduced(basal,dt);
    const double link=soil::Reservoir{gas.temperature,gas.capacity()}.reduced(h*area,dt);
    // Eliminate the twelve finite volumes from the bed upwards.
    double source=bed*c.ground,load=bed;
    double offset[12],slope[12];
    for(int i=11;i>=0;--i) {
        const double dz=thermal::Wet::edge(i+1,height)-thermal::Wet::edge(i,height);
        const double inertia=dz*densityIce*soil::waterCp/dt;
        const double r=dz/(2.4*area*area);
        slope[i]=1./(1.+r*(inertia+load));
        source=(source+inertia*ice.t[i])*slope[i];
        load=(load+inertia)*slope[i];
        offset[i]=source*r;
    }
    const double film=c.liquid*water::cp/dt;
    const double rhs=input+source+link*gas.temperature+film*c.poolT;
    const double coeff=load+link+film;
    const double emit=area*ir::emissivity;
    double t=ice.t.front();
    for(int j=0;j<20;++j) {
        const double b=emit*ir::sigma*t*t*t;
        const double change=((coeff+b)*t-rhs)/(coeff+4.*b);
        t-=change;
        if(fabs(change)<1.e-9) break;
    }
    c.poolT=c.glacierT=t;
    gas.temperature+=dt*link*(t-gas.temperature)/gas.capacity();
    const double outgoing=emit*ir::flux(t);
    for(int i=0;i<12;++i) ice.t[i]=t=offset[i]+slope[i]*t;
    c.ground+=dt*bed*(t-c.ground)/rockCapacity;
    return outgoing;
}

// Spend excess enthalpy in *each* ice volume, including geothermal
// melting under the weight of overlying material. Remove melted mass
// where it originated. Remap surviving layers by mass overlap.
inline void thaw(Column& c,double pressure,double cover) {
    auto& ice=c.frost.water;
    const double height=c.waterDepth();
    if(!(height>0.)) return;
    double melt=0.,heat=0.,mass[12];
    for(int j=0;j<12;++j) {
        const double top=thermal::Wet::edge(j,height),bottom=thermal::Wet::edge(j+1,height);
        const double p=pressure+gravity*(c.dry+(c.liquid+.5*(top+bottom)*densityIce)/cover);
        mass[j]=(bottom-top)*densityIce;
        const double tm=water::melt(p);
        if(ice.t[j]<=tm) continue;
        // Internal overburden supports a melt film. An exposed film is
        // flashed or frozen at the external pressure by contact() below.
        const double excess=mass[j]*soil::waterCp*(ice.t[j]-tm);
        const double amount=std::min(mass[j],excess/water::offset(tm));
        heat+=amount*tm+(excess-amount*water::offset(tm))/water::cp;
        mass[j]-=amount;
        melt+=amount;
        ice.t[j]=tm;
    }
    if(!melt) return;
    const double loose=std::min(c.ice,melt);
    c.ice-=loose;
    c.loss=std::min(c.bulk,c.loss+(melt-loose));
    c.poolT+=(heat-melt*c.poolT)/(c.liquid+melt);
    c.liquid+=melt;
    const double now=c.waterDepth();
    const auto old=ice.t;
    int i=0;
    for(int j=0;j<12;++j) {
        double need=(thermal::Wet::edge(j+1,now)-thermal::Wet::edge(j,now))*densityIce;
        double used=0.,sum=0.;
        while(i<12 && need>0.) {
            const double take=std::min(need,mass[i]);
            sum+=take*old[i]; used+=take; mass[i]-=take; need-=take;
            if(mass[i]<=0.) ++i;
        }
        ice.t[j]=used>0.?sum/used:old[j];
    }
    c.meter.latent-=melt*water::fusion;
}

// Exposed ice within one thermal diffusion length and any liquid share
// enthalpy with the skin. Outside the sheet include the rock surface
// control volume. The air receives both the mass and the donor's heat.
inline void surface(Column& c,double dt,double rockCapacity,bool separate) {
    auto& gas=c.layers[0];
    const auto mix=Mixture(gas.gas);
    const double pressure=Mixture(c.gas).pressure();
    const double area=separate ? c.meltArea() : 1.;
    thaw(c,pressure,area);
    const double height=c.waterDepth();
    auto& ice=c.frost.water;
    double cap=separate ? 0. : rockCapacity;
    double E=cap*(c.ground-water::triple)+c.liquid*water::cp*(c.poolT-water::triple);
    double active=0.;
    const double penetration=area*sqrt(2.4*dt/(densityIce*soil::waterCp));
    int n=0;
    while(n<12 && thermal::Wet::edge(n,height)<std::min(height,penetration)) {
        const double dz=thermal::Wet::edge(n+1,height)-thermal::Wet::edge(n,height);
        const double mass=densityIce*dz;
        active+=mass;
        E+=mass*soil::waterCp*(ice.t[n]-water::triple);
        ++n;
    }
    // A very thick bottom cell need not participate in surface exchange.
    if(n==12) active=c.ice+c.sheetMass();
    cap+=(active+c.liquid)*soil::waterCp;
    if(!(cap>0.)) return;
    const double t=water::triple+E/(cap+c.liquid*water::extra);
    const double vapor=gas.gas[Vapour],mol=gases[Vapour].molar;
    const double factor=mix.moles*mol/pressure;
    const double transfer=dt/6000.*factor*area*(1.-c.dryCover());
    const auto change=water::contact(cap,t,active,c.liquid,gas.temperature,vapor,
        vapor,transfer,[&](double q) {
            const double p=pressure-gravity*q;
            return water::Pressure{p,p*(vapor-q)/(mix.moles*mol-q)};
        });
    const double q=change.added;
    const double remaining=(active+c.liquid+q)-change.liquid;
    const double delta=remaining-active;
    if(!separate) c.ground=change.t;
    else c.glacierT=change.t;
    for(int j=0;j<n;++j) ice.t[j]=change.t;
    if(n==12 && remaining==0.) {
        // Avoid a hot fictitious remnant after subtracting two almost
        // equal amounts on different sides of the melt transition.
        c.ice=0.; c.loss=c.bulk;
    } else if(delta>=0.) c.ice+=delta;
    else {
        const double amount=std::min(-delta,c.ice);
        c.ice-=amount;
        c.loss=std::min(c.bulk,c.loss+(-delta-amount));
    }
    ice.resize(height,c.waterDepth(),change.t);
    c.meter.deposit+=std::max(0.,q);
    c.meter.sublime+=std::max(0.,-q);
    c.meter.latent+=q*latentH2O+(c.liquid-change.liquid)*water::fusion;
    c.liquid=change.liquid;
    c.poolT=change.t;
    gas.gas[Vapour]-=q; c.gas[Vapour]-=q;
    if(q<0.) gas.temperature+=(-q*soil::waterCp)*(change.t-gas.temperature)/gas.capacity();
}
} // namespace mars::hydro
