#include "validation.hpp"
#include <utility>

namespace mars::storage {
bool valid(const Save& s) {
    if(!(s.camera.x>=0 && s.camera.x<length &&
         s.camera.span>=Camera::minSpan && s.camera.span<=radius*1000. &&
         s.camera.shift>=-.51 && s.camera.shift<=.40) ||
       s.mode<ScaleMode::ruler || s.mode>ScaleMode::hidden || s.world.ticks>1000000000000ULL) return false;
    if(!(s.world.speed>=0 && s.world.speed<4 &&
         (s.meridian==-1 || (s.meridian>=0 && s.meridian<=tau)) &&
         s.orbit.longitude>=0 && s.orbit.longitude<=tau &&
         fabs(s.orbit.latitude)<=tau*.25 && s.orbit.zoom>=Orbit::minZoom && s.orbit.zoom<=Orbit::maxZoom)) return false;
    if(s.orbit.target<0 || s.orbit.target>2 ||
       (s.orbit.target && (!s.orbit.enabled || s.orbit.zoom<.25 || s.orbit.zoom>2.5))) return false;
    if(!(s.world.climate.illumination>0. && std::isfinite(s.world.climate.illumination)) ||
       !std::isfinite(s.world.climate.windPotential)) return false;
    const auto& history=s.world.climate.history;
    if(!(history.escaped>=0 && history.escaped<=s.world.seconds() &&
         history.start<=history.impacts && history.impacts==Impact::countAt(s.world.ticks))) return false;
    if(s.world.climate.cells.size()!=cellCount || s.world.climate.sheet.h.size()!=iceSize) return false;
    if(s.world.climate.caves.size()!=caveCount) return false;
    for(int id=0;id<caveCount;++id) if(!s.world.climate.caves[id].valid(cave::plans()[id])) return false;
    for(double h:s.world.climate.sheet.h) if(!(h>=0 && h<12000.)) return false;
    return validFields(s);
}

// Earlier versions interleave stored fields with derived initial conditions.
// Migrate a private candidate in disk order. Publication is the final move.
bool decode(const std::vector<char>& data,Save& dest) {
    if(!identify(data.size())) return false;
    uint32_t expected;
    memcpy(&expected,data.data()+data.size()-4,4);
    if(checksum(data)!=expected) return false;
    size_t off=0;
    bool complete=true;
    auto get=[&](auto& v){
        if(!complete || sizeof(v)>data.size()-4-off) {
            v={};
            complete=false;
            return;
        }
        memcpy(&v,data.data()+off,sizeof(v));
        off+=sizeof(v);
    };
    uint32_t tag,format,n,mode,paused;
    get(tag); get(format); get(n); get(mode); get(paused);
    if(tag!=magic || format<1 || format>version || layouts[format].size!=data.size() ||
       n!=count || mode>2 || paused>1) return false;
    Save s;
    s.world.paused=paused!=0;
    s.mode=ScaleMode(mode);
    get(s.world.ticks); get(s.camera.x); get(s.camera.span); get(s.camera.shift);
    s.world.climate.history.impacts=Impact::countAt(s.world.ticks);
    std::vector<double> legacy;
    if(format<3) {
        legacy.resize(count);
        for(double& k:legacy) {
            get(k);
            if(!(k>=0 && k<=1000)) return false;
        }
    }
    if(format>=2) {
        uint32_t enabled,speed;
        get(enabled); get(speed);
        if(enabled>1 || speed>3) return false;
        s.orbit.enabled=enabled!=0; s.world.speed=int(speed);
        get(s.meridian); get(s.orbit.longitude); get(s.orbit.latitude); get(s.orbit.zoom);
    }
    if(format>=3) {
        uint32_t w,h,ng;
        get(w); get(h); get(ng);
        if(w!=gridW || h!=gridH || ng!=gasCount) return false;
        auto& climate=s.world.climate;
        for(auto& c:climate.cells) visit(c,get);
        if(format==3) {
            // Replace only the old synthetic equinox pedestal; carry over
            // net accumulation or erosion, gases, temperatures and CO2.
            for(int i=0;i<cellCount;++i) {
                auto& c=climate.cells[i];
                if(!c.validBase()) return false;
                const auto& site=grid()[i];
                const double lat=site.normal.latitude()/deg;
                const double plateau=site.elevation*.001+(lat>0 ? 3.75 : -3.25);
                const double polar=smooth((fabs(lat)-77.)/5.)*smooth(.54+plateau*1.35);
                const double delta=c.ice-densityIce*polar*(lat>0 ? 700. : 850.);
                c.loss=clamp(-delta,0.,c.bulk);
                c.ice=fmax(0.,delta);
            }
        } else {
            for(auto& c:climate.cells) { get(c.loss); get(c.core); }
            for(double& thickness:climate.sheet.h) get(thickness);
            climate.sheet.collect(climate.cells);
        }
    } else {
        // Old saves only contain one line of surface temperatures. Bootstrap
        // the surrounding season, then assimilate each sampled cell once.
        if(!valid(s)) return false;
        const Track track(s.meridian);
        const uint64_t target=s.world.ticks;
        s.world.ticks=uint64_t(fmod(s.world.seconds(),year)/6.);
        const auto elapsed=s.world.ticks;
        s.world.ticks=0;
        s.world.integrate(elapsed,true);
        s.world.ticks=target;
        std::vector<double> sum(cellCount);
        std::vector<int> hits(cellCount);
        for(int i=0;i<count;++i) {
            Vec p=track.at(i*step);
            int k=cellIndex(p.longitude(),p.latitude());
            sum[k]+=legacy[i]; ++hits[k];
        }
        for(int i=0;i<cellCount;++i) if(hits[i]) s.world.climate.cells[i].ground=sum[i]/hits[i];
    }
    if(format>=5) {
        for(auto& c:s.world.climate.cells) thermal(c,get);
    } else {
        for(auto& c:s.world.climate.cells) {
            c.subsurface.at(soil::tenCm)=.5*(c.ground+c.air);
            c.nearAir=.75*c.ground+.25*c.air;
            c.observe(c.nearAir,true);
        }
    }
    auto& history=s.world.climate.history;
    history.impacts=Impact::countAt(s.world.ticks);
    if(format>=6) {
        uint32_t target;
        get(target);
        if(target>2) return false;
        s.orbit.target=int(target);
        get(history.escaped); get(history.start);
        if(format==7) for(int i=0;i<cellCount;++i) {
            double absorb,back,out;
            get(absorb); get(back); get(out);
            if(!(absorb>=0. && absorb<=1. && back>=0. && back<=10000. && out>=0. && out<=10000.)) return false;
        }
        if(format>=8) for(auto& c:s.world.climate.cells) profile(c,get);
    } else {
        // Do not retroactively crater an imported landscape.
        history.start=history.impacts;
        history.escaped=0;
    }
    if(format<8) for(auto& c:s.world.climate.cells) {
        if(!c.validBase()) return false;
        c.stratify();
    }
    std::vector<std::array<double,2>> oldCaves;
    if(format>=12) {
        for(auto& state:s.world.climate.caves) interior(state,get);
    } else if(format>=9) {
        oldCaves.resize(caveCount);
        for(auto& pair:oldCaves) {
            get(pair[0]); get(pair[1]);
            if(!(pair[0]>=70. && pair[0]<500. && pair[1]>=0. && pair[1]<1.e7)) return false;
        }
    }
    if(format>=10) {
        for(auto& c:s.world.climate.cells) depths(c,get);
    } else if(format>=3) {
        for(int i=0;i<cellCount;++i) {
            auto& c=s.world.climate.cells[i];
            if(!c.validBase()) return false;
            c.medium(grid()[i].inertia).seed(c.subsurface,c.core,c.subsurface.at(soil::tenCm));
        }
    }
    if(format>=11) {
        for(auto& c:s.world.climate.cells) geology(c,get);
    } else if(format>=3) {
        // A pre-geology save has no buried inventory. Bootstrap once,
        // keeping all stored thermal nodes and surface reservoirs intact.
        for(auto& c:s.world.climate.cells) c.strata.stone=c.ground;
    }
    if(format<13) {
        for(auto& c:s.world.climate.cells) {
            if(!c.validBase()) return false;
            // Retain the original inventories and independent validation of
            // layer totals. Only the definition of the mean has changed.
            double heat=0.;
            for(const auto& l:c.layers) heat+=l.heat();
            c.air=heat/(Mixture(c.gas).capacity+c.haze*soil::waterCp);
        }
    }
    if(format>=3 && format<12) {
        // Old cave frost is conserved in kg despite the new wall areas.
        // Debit the atmosphere for the newly resolved interior gas once.
        if(!validFields(s)) return false;
        s.world.climate.initCaves(oldCaves);
    }
    auto& climate=s.world.climate;
    // Older layouts had no horizontal momentum. Reset the wind even
    // after reconstructing the season of a legacy transect, before
    // computing the energy origin for a world without saved statistics.
    if(format<17) {
        for(auto& c:climate.cells) c.wind={};
        climate.windPotential=0.;
    }
    if(format<14) {
        // Preserve the heat and frost of each formerly uniform slab.
        for(auto& state:climate.caves) for(auto& z:state.zone)
            for(auto& part:z.skin) part.uniform(part.t);
    }
    if(format>=13) {
        material(climate,get);
        auto& a=climate.archive;
        const int fields=format<15 ? stats::LegacyFields : stats::Fields;
        if(!getSeries(a.recent,get,fields) || !getSeries(a.annual,get,fields) || !getSeries(a.longTerm,get,fields)) return false;
    } else {
        for(auto& c:climate.cells) {
            if(!c.valid()) return false;
            c.boundT=c.ground;
            c.stones.seed(c.strata.stone);
            thermal::initIce(c);
        }
        for(auto& state:climate.caves) for(auto& z:state.zone) z.stones.seed(z.skin[cave::Floor].t);
        climate.log(s.world.seconds(),true);
    }
    if(format>=14) walls(climate,get);
    if(format>=15) phases(climate,get);
    else for(auto& c:climate.cells) {
        c.glacierT=c.frost.water.t[0];
        c.poolT=c.ground;
    }
    // Only unfinished ledger entries from older models used the
    // old constant coefficient. Never apply it to a new physics step.
    for(auto& c:climate.cells) {
        if(format>=16) get(c.meter.solarAir);
        else c.meter.solarAir=.07*c.meter.solar;
    }
    if(format>=17) winds(climate,get);
    if(!complete || off!=data.size()-4 || !valid(s)) return false;
    dest=std::move(s);
    return true;
}
} // namespace mars::storage
