#pragma once
#include "light.hpp"
#include <vector>

namespace mars {
// Cache in world coordinates. The active relief frequencies change on zoom.
// A collision is a miss, never a substitution of a neighbouring stone.
struct StoneCache {
    struct Entry { double x=0, width=0, elevation=0, slope=0; };
    std::vector<Entry> slots=std::vector<Entry>(8192);
    unsigned surveyVersion=0;
    double resolution=0;
    uint64_t hits=0, misses=0;

    Entry sample(double x,double width,double scale,uint32_t key,Relief& relief) {
        if(resolution!=scale || surveyVersion!=surveyId) {
            surveyVersion=surveyId;
            for(auto& slot:slots) slot.width=0;
            resolution=scale;
        }
        Entry& e=slots[mixBits(key)%slots.size()];
        if(e.x==x && e.width==width) { ++hits; return e; }
        ++misses;
        e={x,width,relief.height(x),clamp((relief.height(x-width*.43)-relief.height(x+width*.43))
                                         /(.86*width),-.65,.65)};
        return e;
    }
};

// A cell belongs to a fixed interval of the profile. Integer cell counts per
// MOLA interval keep the distribution continuous across the profile seam.
struct Ground {
    struct Layer {
        int tilesPerInterval;
        double density;
        double depth; // range of burial depths, in metres
    };
    // Draw buried fragments first. Large surface stones occlude the gravel.
    static constexpr Layer layers[]={
        {190643, .91, .095}, {70853, .84, .19}, {24109, .69, .31}, {7891, .49, .62},
        {256631, .89, 0}, {97517, .81, 0}, {36451, .76, 0},
        { 11467, .64, 0}, { 3719, .51, 0}, { 1381, .14, 0}
    };

    struct Random {
        uint32_t state;
        double next() {
            state+=0x9e3779b9u;
            return double(mixBits(state))*(1./4294967296.);
        }
    };

    Surface& view;
    const Camera& camera;
    const double scale, base;
    Relief relief;
    const double centre;

    Ground(Surface& surface,const Camera& cam)
        : view(surface),camera(cam),scale(view.h/cam.span),
          base(view.h*(.583+cam.shift)),relief(1./scale),centre(relief.height(cam.x)) {}

    // A thin sunlit rim and weathered material below the exposed edge.
    // Sample the slope over a physical distance, independent of screen zoom.
    void soil() {
        const double strength=smooth((scale-2)/24.);
        const int reach=int(fmax(1.,round(.012*scale)));
        for(int x=0;x<view.w;++x) {
            int l=x<reach ? 0 : x-reach, r=x+reach>=view.w ? view.w-1 : x+reach;
            const double slope=(view.edge[l].top-view.edge[r].top)/(r-l);
            const double top=view.edge[x].top;
            const Pixel dust=mix(0x9a4930,0xffbb78,.53+slope*.88);
            const Pixel earth=mix(0x70382a,0xc96a40,.53+slope*.44);
            const int first=int(fmax(0.,ceil(top))), last=int(fmin(view.h,top+.19*scale));
            for(int y=first;y<last;++y) {
                double depth=(y+.5-top)/scale;
                Pixel& p=view.pixels[size_t(y)*view.w+x];
                Pixel color=mix(dust,earth,smooth(depth/.018));
                p=mix(p,color,strength*(1.-smooth(depth/.19)));
            }
        }
    }

    template<class Emit>
    void projectStone(double x,double width,double depth,Random rng,StoneCache* cache,
                      double threshold,Emit& emit) {
        const double size=scale*width;
        if(size<threshold) return;
        const auto site=cache ? cache->sample(x,width,scale,rng.state,relief) :
            StoneCache::Entry{x,width,relief.height(x),
                clamp((relief.height(x-width*.43)-relief.height(x+width*.43)) /(.86*width),-.65,.65)};
        const double ground=site.elevation, slope=site.slope;
        const double angle=(x-camera.x)/radius;
        const double cx=view.w*.5+(radius+ground)*sin(angle)*scale;
        const double cy=base+(centre-ground+depth+(radius+ground)*(1.-cos(angle)))*scale;
        const int first=int(fmax(0.,floor(cx-size*.5)));
        const int last=int(fmin(view.w,ceil(cx+size*.5)));
        if(first>=last || cy+size<0 || cy-size>=view.h) return;
        const double height=size*(.26+.39*rng.next());
        const double peak=.21+.38*rng.next(), shoulder=.64+.23*rng.next();
        const double bevel=.47+.49*rng.next();
        const double opacity=smooth((size-1.1)/2.8)*(depth>0 ? .43 : 1.);
        // Keep the old shape sequence after removing two palette draws.
        rng.next(); rng.next();
        const double chip=.06+.11*rng.next(), ledge=.32+.46*rng.next();
        const double foot=.19+.41*rng.next();
        emit(Stone{cx,cy,size,height,slope,peak,shoulder,bevel,opacity,chip,ledge,foot});
    }

    void raster(const Stone& stone,const Light* light=nullptr) {
        const double cx=stone.cx,cy=stone.cy,size=stone.size,height=stone.height;
        const int first=int(fmax(0.,floor(cx-size*.5)));
        const int last=int(fmin(view.w,ceil(cx+size*.5)));
        // A single matte material and light sample for the entire stone.
        const int anchor=int(clamp(cx,0.,view.w-1.));
        const double bed=cy+(light ? light[anchor].thickness() : 0.);
        if(bed-size>=view.h) return;
        Pixel basalt=0x684338;
        if(light) {
            Light gain=light[anchor];
            gain.surface=gain.rock;
            basalt=exposure(basalt,gain,0);
        }
        for(int i=first;i<last;++i) {
            const double dx=i+.5-cx,u=saturate(dx/size+.5);
            const double roof=stone.roof(dx,u,bed-cy);
            const double bottom=bed+stone.slope*dx+height*(.15+.34*smooth(fmin(u/stone.foot,(1.-u)/.27)));
            const int y0=int(fmax(0.,floor(roof))),y1=int(fmin(view.h,ceil(bottom)));
            for(int j=y0;j<y1;++j) {
                const double coverage=saturate(fmin(j+1.,bottom)-fmax(double(j),roof));
                Pixel& dest=view.pixels[size_t(j)*view.w+i];
                dest=mix(dest,basalt,stone.opacity*coverage);
            }
        }
    }

    template<class Emit>
    void stones(StoneCache* cache,double threshold,Emit emit) {
        for(const auto& layer:layers) {
            const double cell=step/layer.tilesPerInterval;
            if(cell*scale*.60<threshold) continue;
            const int64_t total=int64_t(layer.tilesPerInterval)*count;
            const double half=.51*view.w/scale;
            const int64_t first=int64_t(floor((camera.x-half)/cell));
            const int64_t last=int64_t(floor((camera.x+half)/cell));
            for(int64_t i=first;i<=last;++i) {
                int64_t id=i%total;
                if(id<0) id+=total;
                Random rng{uint32_t(id)^uint32_t(layer.tilesPerInterval)*0x9e3779b9u};
                if(rng.next()>layer.density) continue;
                double width=cell*(.14+.46*rng.next());
                double x=(i+.5+(.86-width/cell)*(rng.next()-.5))*cell;
                double depth=layer.depth>0 ? width*.65+layer.depth*rng.next() : 0.;
                projectStone(x,width,depth,rng,cache,threshold,emit);
            }
        }
    }
};

// Hysteresis avoids quality oscillation. A settled camera always gets full detail.
struct Detail {
    int slow=0, fast=0;
    bool reduced=false;
    void record(double ms) {
        slow=ms>18 ? slow+1 : 0;
        fast=ms<12 ? fast+1 : 0;
        if(slow>=3) reduced=true;
        if(fast>=15) reduced=false;
    }
    double threshold(bool moving) const { return moving && reduced ? 3. : 1.1; }
};

inline void drawLandscape(Surface& surface,const Camera& camera,StoneCache* cache=nullptr,
                          double threshold=1.1,const Sun* sun=nullptr) {
    surface.draw(camera);
    std::vector<Light> light;
    if(surface.pixels && surface.w>=2 && camera.span<surface.h*.5) {
        Ground terrain(surface,camera);
        terrain.soil();
        std::vector<Stone> stones;
        terrain.stones(cache,threshold,[&](const Stone& rock){stones.push_back(rock);});
        if(sun) illuminate(surface,camera,*sun,light,stones);
        for(const auto& rock:stones) terrain.raster(rock,sun?light.data():nullptr);
    } else if(surface.pixels && sun) illuminate(surface,camera,*sun,light);
}
} // namespace mars
