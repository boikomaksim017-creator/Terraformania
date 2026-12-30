#pragma once
#include "probe.hpp"
#include <memory>

namespace mars::probe {
struct Controls {
    bool visible=true,adaptive=false,lines=false,arrows=false;
    int x=-1,y=-1,opacity=1,species=0;
    bool expanded=false,request=false;
    Field extra=Field::none;
    Location pin;
    Field field(bool globe) const { return !globe && extra!=Field::none ? extra : fromMap(fields.chart); }
    void cycle(int direction) {
        const int first=int(Field::height),n=int(Field::end)-first;
        const int index=extra==Field::none ? (direction>0?0:n-1) : (int(extra)-first+n+direction)%n;
        extra=Field(index+first);
        species=0;
    }
    void leave() { x=y=-1; }
    void togglePin(int px,int py) {
        x=px; y=py;
        request=!pin.valid();
        pin={};
    }
};
struct Rect {
    int x,y,w,h;
    Pixel colour;
    unsigned alpha;
};
struct Overlay {
    std::vector<Rect> layer,hud;
    unsigned revision=0;
    void reset() {
        static unsigned sequence=0;
        revision=++sequence;
        layer.clear();
    }
    void paint(Surface& image,const std::vector<Rect>& items) const {
        for(auto& r:items) {
            const int last=std::min(image.w,r.x+r.w);
            for(int y=std::max(0,r.y);y<std::min(image.h,r.y+r.h);++y) {
                Pixel* line=image.pixels+size_t(y)*image.w;
                for(int x=std::max(0,r.x);x<last;++x) line[x]=blend(line[x],r.colour,r.alpha);
            }
        }
    }
};
// Invert the same orthographic projection and use the exact column edges
// used by the renderer. The far arc is traversed from bottom to top.
struct Slice {
    double x,top,ppm;
    Vec p;
    Deposit ice;
    VoidSpan cut;
    int face[2]={cave::Ceiling,cave::Floor};
    double lip;
    Slice(const Surface& mesh,const Surface::Projection& v,const Camera& cam,int px,bool farSide) {
        top=farSide?mesh.edge[px].bottom:mesh.edge[px].top;
        const double a=atan2(px+.5-.5*mesh.w,v.cy-top);
        x=wrap(cam.x+a*radius);
        p=Track(activeSection.longitude).at(x);
        ppm=(farSide?-1.:1.)*v.scale;
        ice=fields.section(p);
        if(!farSide && cam.span<18000.) cut=cavityAt(x);
        lip=2./v.scale;
        if(cut.id>=0) {
            const auto left=cavityAt(x-.25),right=cavityAt(x+.25);
            if(left.id!=cut.id || right.id!=cut.id || fabs(right.roof-left.roof)>.5)
                face[0]=cave::Wall;
            if(left.id!=cut.id || right.id!=cut.id || fabs(right.floor-left.floor)>.5)
                face[1]=cave::Wall;
        }
    }
    double depth(double y) const { return (y-top)/ppm; }
    double screen(double d) const { return top+ppm*d; }
    Location locate(double d,const Profile& profile) const {
        Location loc{p,Part::soil,d};
        if(cut.id>=0 && d>=0.) {
            const bool roof=!cut.open() && d<=cut.roof && d>=cut.roof-lip;
            const bool floor=d>=cut.floor && d<cut.floor+lip;
            if(roof || floor || cut.contains(d)) {
                loc.caveId=cut.id;
                loc.room=caverns()[cut.id].roomAt(cut.north,cut.east);
                loc.part=Part::gas;
                if(roof || floor) {
                    loc.part=Part::skin; loc.index=face[floor?1:0];
                    loc.depth=floor?cut.floor:cut.roof;
                }
                return loc;
            }
        }
        if(!cut.open() && d>=-lip && d<=0.) {
            loc.part=Part::surface; loc.depth=0.;
        } else if(d<0.) {
            if(-d>profile.air.back().centre) return {};
            loc.part=Part::air;
            loc.index=profile.layer(-d);
        } else if(d<ice.dry) loc.part=Part::dry;
        else if(d<ice.dry+ice.water) loc.part=Part::water;
        loc.overburden=ice.dry+ice.water;
        return loc;
    }
};
struct Strip { int x,y,end; double first,last; Part part; };
struct Section {
    Surface mesh;
    Surface::Projection view{};
    std::vector<Strip> strips;
    std::vector<std::unique_ptr<Profile>> data;
    std::vector<int> active;
    StoneCache cache;
    unsigned builds=0;
    double minimum=0.,maximum=0.;
    const Profile& profile(const Climate& state,Vec p) {
        if(data.empty()) data.resize(cellCount);
        const int i=cellIndex(p.longitude(),p.latitude());
        if(!data[i]) {
            active.push_back(i);
            data[i]=std::make_unique<Profile>(state,p);
        }
        return *data[i];
    }
    void clear() {
        for(int i:active) data[i].reset();
        active.clear(); strips.clear();
        minimum=INFINITY; maximum=-INFINITY;
    }
    void add(int x,int y,int end,double first,double last,Part part) {
        if(y>=end || !std::isfinite(first) || !std::isfinite(last)) return;
        minimum=std::min({minimum,first,last});
        maximum=std::max({maximum,first,last});
        strips.push_back({x,y,end,first,last,part});
    }
    // Break only at physical interfaces, grid nodes and highlighted surface
    // lines. No vertical interpolation across two gas volumes or a void.
    void column(const Context& env,const Slice& s,int x,int begin,int end) {
        if(begin>=end) return;
        const auto& pr=profile(env.state,s.p);
        int rows[96]={begin,end};
        int n=2;
        auto split=[&](double d) {
            const double y=s.screen(d);
            if(y>begin && y<end) rows[n++]=int(ceil(y-.5));
        };
        split(-pr.air.back().centre);
        for(auto& a:pr.air) split(-a.base);
        split(-s.lip);
        split(s.ice.dry);
        split(s.ice.dry+s.ice.water);
        if(s.cut.id>=0) {
            split(s.cut.roof-s.lip); split(s.cut.roof);
            split(s.cut.floor); split(s.cut.floor+s.lip);
        }
        const double cover=s.ice.dry+s.ice.water;
        if(env.field==Field::temp || env.field==Field::flow) {
            for(int j=1;j<6;++j) split(thermal::Dry::edge(j,s.ice.dry));
            for(int j=1;j<12;++j) split(s.ice.dry+thermal::Wet::edge(j,s.ice.water));
            for(double d:soil::z) split(cover+d);
        } else {
            for(int k:soil::first) split(cover+soil::face(k));
        }
        std::sort(rows,rows+n);
        for(int i=1;i<n;++i) {
            const int y=rows[i-1],stop=rows[i];
            if(stop<=y) continue;
            const auto loc=s.locate(s.depth((y+stop)*.5),pr);
            if(!loc.valid()) continue;
            Sample sample(env,pr,loc,s.ice);
            double a=sample.value(env.field),b=a;
            if(std::isfinite(a) && stop-y>1 &&
               (env.field==Field::height || (env.field==Field::temp && (loc.part==Part::soil || loc.frozen())))) {
                sample.where.depth=s.depth(y+.5); a=sample.value(env.field);
                sample.where.depth=s.depth(stop-.5); b=sample.value(env.field);
            }
            add(x,y,stop,a,b,loc.part);
        }
    }
    // The stone sampler follows the rasterizer's order, burial, frost offset
    // and chipped silhouette. Sampling a group never spawns a thermal body.
    void rocksAt(const Context& env,const Camera& cam,const Controls& ui,Location& hover,double threshold,bool rebuild) {
        if(cam.span>=mesh.h*.5) return;
        Ground(mesh,cam).stones(&cache,threshold,[&](const Stone& rock) {
            if(rock.opacity<.25) return;
            const int left=std::max(0,int(floor(rock.cx-rock.size*.5)));
            const int right=std::min(mesh.w,int(ceil(rock.cx+rock.size*.5)));
            const bool tint=rebuild && (env.field==Field::temp || env.field==Field::density ||
                             env.field==Field::conductivity) && rock.opacity>.5;
            if(!tint && (ui.x<left || ui.x>=right)) return;
            const int anchor=int(clamp(rock.cx,0.,mesh.w-1.));
            const Slice s(mesh,view,cam,anchor,false);
            Location block{s.p,Part::rock,s.depth(rock.cy),int(rock.type)};
            block.width=rock.size/view.scale; block.height=rock.height/view.scale;
            block.buriedRock=rock.buried;
            if(rock.inside && s.cut.id>=0) {
                block.caveId=s.cut.id;
                block.room=caverns()[s.cut.id].roomAt(s.cut.north,s.cut.east);
                block.buriedRock=false;
            }
            const double shift=rock.inside ? 0. : (s.ice.water+s.ice.dry)*view.scale;
            for(int i=left;i<right;++i) {
                const double dx=i+.5-rock.cx,u=saturate(dx/rock.size+.5);
                const double roof=rock.roof(dx,u,shift);
                const double base=rock.cy+shift+rock.slope*dx+rock.height*(.15+.34*smooth(fmin(u/rock.foot,(1.-u)/.27)));
                if(i==ui.x && ui.y+.5>=roof && ui.y+.5<base) {
                    hover=block;
                    hover.depth=s.depth(ui.y+.5);
                }
                if(tint) {
                    const double v=Sample(env,profile(env.state,s.p),block,s.ice).value(env.field);
                    add(i,std::max(0,int(ceil(roof-.5))),std::min(mesh.h,int(ceil(base-.5))),v,v,Part::rock);
                }
            }
        });
    }
    Location scan(const Context& env,const Camera& cam,const Controls& ui,double threshold,bool rebuild) {
        if(rebuild) { view=mesh.project(cam); ++builds; }
        Location hit;
        const int middle=int(clamp(ceil(view.cy-.5),0.,mesh.h));
        for(int x=0;x<mesh.w;++x) {
            if((!rebuild || env.field==Field::none) && x!=ui.x) continue;
            if(mesh.edge[x].bottom<=mesh.edge[x].top) continue;
            for(int side=0;side<2;++side) {
                const int startRow=side?middle:0,stop=side?mesh.h:middle;
                if(startRow>=stop) continue;
                Slice s(mesh,view,cam,x,side!=0);
                if(rebuild && env.field!=Field::none) column(env,s,x,startRow,stop);
                if(x==ui.x && ui.y>=startRow && ui.y<stop) {
                    hit=s.locate(s.depth(ui.y+.5),profile(env.state,s.p));
                }
            }
        }
        rocksAt(env,cam,ui,hit,threshold,rebuild);
        if(hit.valid() && hit.depth>=-2./view.scale) {
            const Track t(activeSection.longitude);
            const double x=radius*atan2(hit.p.dot(t.b),hit.p.dot(t.a));
            for(auto& pit:activeSection.craters) if(hypot(remainder(x-pit.x,length),pit.offset)<=pit.diameter*.5) {
                hit.crater=pit.diameter; hit.impactTick=pit.impactTick;
            }
        }
        return hit;
    }
    void colour(Overlay& canvas,const Scale& scale,const Controls& ui) const {
        constexpr unsigned opacity[]={112,188,244};
        auto& dst=canvas.layer;
        for(auto& band:strips) {
            const double a=scale.position(band.first),b=scale.position(band.last);
            const int h=band.end-band.y;
            const int pieces=1+int(fmin(h-1.,fabs(saturate(b)-saturate(a))*144.));
            const bool boundary=band.part==Part::skin || band.part==Part::surface;
            auto normal=[&](double dy) { return h>1 ? a+(b-a)*dy/(h-1) : a; };
            for(int k=0;k<pieces;++k) {
                const int y=h*k/pieces,end=h*(k+1)/pieces;
                const double t=normal(.5*(y+end-1));
                const auto ink=legendColour(t,scale.field==Field::balance);
                dst.push_back({band.x,band.y+y,1,end-y,ink,boundary?246u:opacity[ui.opacity]});
            }
            if(ui.lines && h>1 && a!=b && (scale.field==Field::temp || scale.field==Field::height)) {
                for(int level=1;level<10;++level) {
                    const double t=(level*.1-a)/(b-a);
                    if(t>=0. && t<1.) dst.push_back({band.x,band.y+int(round(t*(h-1))),1,1,0x101d25,168});
                }
            }
        }
    }
};
} // namespace mars::probe
