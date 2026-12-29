#pragma once
#include "climate.hpp"

namespace mars {
enum class Chart { natural,temperature,pressure,humidity,soil,water,dry };
constexpr const wchar_t* legends[]={
    L"Рельеф",L"Воздух   −100 … −40 °C", L"Давление   200 … 1 000 Па",
    L"Влажность   0 … 100 %", L"Вода в грунте   0 … 0,4 кг/м²",
    L"Лёд H₂O   0 … 1 000 м · лог.", L"Лёд CO₂   0 … 3 м · лог."
};
inline double humidity(const Column& c,const Mixture& air) {
    return air.partial(c.gas[Vapour],Vapour)/saturationPa(c.air);
}

struct Reading { float ice,dry,value,haze; };
struct Deposit { float water,dry; };

// A read-only publication for both renderers, replaced on the UI thread.
// Coordinates are cell-centred and continuous over the longitude seam.
struct ClimateMap {
    Chart chart=Chart::natural;
    unsigned revision=0;
    std::vector<Reading> pixels=std::vector<Reading>(cellCount);
    std::vector<Deposit> depth=std::vector<Deposit>(cellCount);
    void update(const Climate& state,Chart mode) {
        chart=mode;
        for(int i=0;i<cellCount;++i) {
            const auto& c=state.cells[i];
            const double water=c.ice/densityIce,dry=c.dry/densityCO2;
            double v=0;
            switch(chart) {
                case Chart::temperature: v=(c.air-173.15)/60.; break;
                case Chart::pressure: v=(Mixture(c.gas).pressure()-200.)/800.; break;
                case Chart::humidity: v=humidity(c,Mixture(c.gas)); break;
                case Chart::soil: v=c.bound/.4; break;
                case Chart::water: v=log1p(water*100000.)/log(100000001.); break;
                case Chart::dry: v=log1p(dry*1000.)/log(3001.);; break;
                default: break;
            }
            pixels[i]={float(c.iceCover()),float(c.dryCover()),float(saturate(v)),
                       float(1.-exp(-c.haze*80.))};
            depth[i]={float(water),float(dry)};
        }
        ++revision;
    }
    Reading sample(Vec p) const {
        double x=p.longitude()*gridW/tau-.5, y=(.25-p.latitude()/tau)*gridW-.5;
        int i=int(floor(x)),j=int(floor(y));
        auto get=[&](int a,int b) {
            return pixels[(b<0?0:b>=gridH?gridH-1:b)*gridW+(a+gridW)%gridW];
        };
        auto mixReading=[](Reading a,Reading b,float t) {
            return Reading{a.ice+t*(b.ice-a.ice),a.dry+t*(b.dry-a.dry),
                           a.value+t*(b.value-a.value),a.haze+t*(b.haze-a.haze)};
        };
        return mixReading(mixReading(get(i,j),get(i+1,j),float(x-i)),
                          mixReading(get(i,j+1),get(i+1,j+1),float(x-i)),float(y-j));
    }
};
inline ClimateMap fields;
inline Pixel legendColour(double t) {
    constexpr Pixel stops[]={0x122637,0x236377,0x609786,0xdab275,0xf5ebca};
    t=saturate(t)*4.;
    const int k=t>=4. ? 3 : int(t);
    return mix(stops[k],stops[k+1],t-k);
}
} // namespace mars
