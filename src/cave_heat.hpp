#pragma once
#include "grid.hpp"

namespace mars {
// Index by column so each climate worker owns all its underground reservoirs.
// Each entry is visited on the same staggered clock as its parent column.
inline const std::vector<std::vector<int>>& caveCells() {
    static const auto table=[] {
        std::vector<std::vector<int>> byCell(cellCount);
        for(int i=0;i<caveCount;++i) {
            const Vec p=caverns()[i].site;
            byCell[cellIndex(p.longitude(),p.latitude())].push_back(i);
        }
        return byCell;
    }();
    return table;
}
struct CaveState {
    double wall=210.,frost=0.; // K and kg H2O per m² of interior
    static constexpr double capacity=540000.; // J/(m² K), effective rock skin
    bool valid() const { return wall>=70. && wall<500. && frost>=0. && frost<1.e7; }

    // One well-mixed thermal reservoir. Heat goes both ways through rock
    // and through the opening. The caller diverts net radiation from
    // the surface budget, so a skylight never duplicates incident power.
    void exchange(const Cavern& cave,Column& c,double area,
                    double absorbed,double dt,const soil::Medium& medium) {
        auto& air=c.layers.front();
        const Mixture low(air.gas);
        const double pressure=Mixture(c.gas).pressure();
        const double ratio=cave.walls()/area;
        const double window=cave.aperture()/cave.walls();
        // Implicit conductances including the finite external heat capacities.
        const double ventilation=.56*sqrt(pressure/610.)*window;
        const soil::Contact contact(cave.axisDepth()); // chamber axis in Cavern::section
        const double surrounding=contact.temperature(c.subsurface);
        const int j=soil::layer(cave.axisDepth());
        const double rock=medium.conductivity[j]/cave.depth;
        const double ka=ventilation/(1.+dt*ventilation*ratio/low.capacity);
        const double kr=rock/(1.+dt*rock*ratio*contact.inverseCapacity(medium.heat));
        const double g=capacity+frost*soil::waterCp+dt*(ka+kr);
        double next=wall+dt*(ka*(air.temperature-wall)+kr*(surrounding-wall)+window*absorbed)/g;
        // Vapour diffusion through a ventilated opening, using the pressure
        // of the actual lowest layer. Bound the flux by supply on either side.
        const double vapour=pressure*low.fraction(air.gas[Vapour],Vapour);
        const double transfer=.012*dt*window*gases[Vapour].molar/(gasConstant*air.temperature);
        auto wallAfter=[&](double kg) {
            const double added=soil::waterCp*std::max(0.,kg);
            return next+(kg*latentH2O+added*(air.temperature-next))/(g+added);
        };
        auto demand=[&](double kg){return transfer*(vapour-saturationPa(wallAfter(kg)));};
        const double requested=demand(0.);
        double mass=clamp(requested,-frost,air.gas[Vapour]/ratio);
        // Latent feedback can be stiff for a warm wall carrying old frost.
        if(mass!=0.) {
            double lo=fmin(0.,mass),hi=fmax(0.,mass);
            if((mass>0. && demand(mass)<mass) || (mass<0. && demand(mass)>mass)) {
                for(int iteration=0;iteration<20;++iteration) {
                    const double trial=.5*(lo+hi);
                    if(demand(trial)>trial) lo=trial; else hi=trial;
                }
                mass=.5*(lo+hi);
            }
        }
        next=wallAfter(mass);
        const double delivery=soil::waterCp*std::max(0.,-mass);
        air.temperature+=ratio*(dt*ka+delivery)*(next-air.temperature)/(low.capacity-mass*ratio*soil::waterCp);
        contact.add(c.subsurface,dt*ratio*kr*(next-surrounding),medium.heat);
        air.gas[Vapour]=fmax(0.,air.gas[Vapour]-ratio*mass);
        frost+=mass;
        wall=next;
        // Pore gas and the interior exchange through the permeable lining.
        // Closed pores have no gas path. Mass uses the wall/cell area ratio.
        auto& b=c.strata.bed[j];
        const double empty=b.empty(soil::width(j));
        if(empty>0.) {
            const double k=.0003*610./pressure*(empty/soil::width(j))/.25;
            const double rate=dt*k/(1.+dt*k*ratio/empty);
            const double t=c.meanBed(j);
            const double sat=saturationPa(wall)*gases[Vapour].molar/(gasConstant*wall);
            const double q=clamp(rate*(b.vapour/empty-sat),-frost,b.vapour/ratio);
            b.vapour=std::max(0.,b.vapour-q*ratio);
            const double added=soil::waterCp*std::max(0.,q);
            wall+=(q*latentH2O+added*(t-wall))/(capacity+frost*soil::waterCp+added);
            frost+=q;
            if(q<0.) {
                const double change=-q*ratio*soil::waterCp*(wall-t)/b.capacity();
                for(int i=soil::first[j];i<soil::first[j+1];++i) c.node(i)+=change;
            }
        }
    }
};
} // namespace mars
