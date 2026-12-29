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
                    double absorbed,double dt) {
        auto& air=c.layers.front();
        const Mixture low(air.gas);
        const double pressure=Mixture(c.gas).pressure();
        const double ratio=cave.walls()/area;
        const double window=cave.aperture()/cave.walls();
        // Implicit conductances including the finite external heat capacities.
        const double ventilation=.56*sqrt(pressure/610.)*window;
        const soil::Contact contact(cave.axisDepth()); // chamber axis in Cavern::section
        const double surrounding=contact.temperature(c.subsurface);
        const double rock=2./cave.depth;
        const double ka=ventilation/(1.+dt*ventilation*ratio/low.capacity);
        const double kr=rock/(1.+dt*rock*ratio*contact.inverseCapacity());
        const double g=capacity+dt*(ka+kr);
        double next=wall+dt*(ka*(air.temperature-wall)+kr*(surrounding-wall)+window*absorbed)/g;
        // Vapour diffusion through a ventilated opening, using the pressure
        // of the actual lowest layer. Bound the flux by supply on either side.
        const double vapour=pressure*low.fraction(air.gas[Vapour],Vapour);
        const double transfer=.012*dt*window*gases[Vapour].molar/(gasConstant*air.temperature);
        auto demand=[&](double kg){return transfer*(vapour-saturationPa(next+kg*latentH2O/g));};
        const double requested=demand(0.);
        double mass=clamp(requested,-frost,air.gas[Vapour]/ratio);
        // Latent feedback can be stiff for a warm wall carrying old frost.
        if(mass!=0.) {
            double lo=fmin(0.,mass),hi=fmax(0.,mass);
            if((mass>0. && demand(mass)<mass) || (mass<0. && demand(mass)>mass)) {
                for(int j=0;j<20;++j) {
                    const double trial=.5*(lo+hi);
                    if(demand(trial)>trial) lo=trial; else hi=trial;
                }
                mass=.5*(lo+hi);
            }
        }
        next+=mass*latentH2O/g;
        air.temperature+=dt*ratio*ka*(next-air.temperature)/low.capacity;
        contact.add(c.subsurface,dt*ratio*kr*(next-surrounding));
        air.gas[Vapour]=fmax(0.,air.gas[Vapour]-ratio*mass);
        frost+=mass;
        wall=next;
    }
};
} // namespace mars
