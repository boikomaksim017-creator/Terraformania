#pragma once
#include "../planet/grid.hpp"
#include <array>
#include <algorithm>

namespace mars::cave {
constexpr int rooms=3,faces=3,patches=rooms*faces;
enum Face { Floor,Wall,Ceiling };
using Fractions=std::array<double,patches>;
struct SurfacePart {
    double area=0.,depth=0.,sky=0.; // m², m, effective aperture seen in m²
    void add(double a,double d) { area+=a; depth+=a*d; }
};
struct Chamber {
    double volume=0.,centre=0.,area=0.;
    std::array<SurfacePart,faces> part{};
};
struct Passage { double area=0.,level=0.,height=0.; };

// A fixed quadrature of the same arched solid used by the renderer.
// One angular transfer table per cave, independent of the camera.
struct Plan {
    static constexpr int sectors=16,rings=9;
    std::array<Chamber,rooms> room{};
    std::array<Passage,2> passage{};
    double area=0.,mouth=0.,elevation=0.;
    double east,north; // unit axis from gallery 0 to gallery 2
    std::array<std::array<std::array<float,patches>,sectors>,rings> rays{};
    explicit Plan(const Cavern& c):mouth(c.aperture()),east(sin(c.azimuth)),north(cos(c.azimuth)) {
        elevation=atlas().elevation(c.site.longitude(),c.site.latitude());
        constexpr int nx=72,ny=36;
        constexpr double du=2./nx,dv=2./ny;
        const double dx=c.major*du,dy=c.minor*dv;
        // Cell-centred heights. Neighbour differences give projected
        // area and the extra steep surface area belonging to the walls.
        struct Sample { double top=0.,bottom=0.; };
        Sample mesh[nx][ny]{};
        for(int x=0;x<nx;++x) for(int y=0;y<ny;++y) {
            const auto v=c.sectionAB((x+.5)*du-1.,(y+.5)*dv-1.);
            mesh[x][y]={v.roof,v.floor};
        }
        for(int x=0;x<nx;++x) for(int y=0;y<ny;++y) {
            const auto s=mesh[x][y];
            if(s.bottom<=s.top) continue;
            auto& r=room[c.room((x+.5)*du-1.)];
            const double dv3=dx*dy*(s.bottom-s.top);
            r.volume+=dv3;
            r.centre+=dv3*.5*(s.top+s.bottom);
            auto add=[&](int side,double z,double zx,double zy) {
                if(!x || mesh[x-1][y].bottom==0.) zx=c.axisDepth();
                if(!y || mesh[x][y-1].bottom==0.) zy=c.axisDepth();
                const double a=(z-zx)/dx,b=(z-zy)/dy;
                const double factor=sqrt(1.+a*a+b*b);
                const double flat=dx*dy/factor;
                r.part[side].add(flat,z);
                r.part[Wall].add(dx*dy*factor-flat,z);
            };
            add(Floor,s.bottom,x?mesh[x-1][y].bottom:0.,y?mesh[x][y-1].bottom:0.);
            if(s.top>0.) add(Ceiling,s.top,x?mesh[x-1][y].top:0.,y?mesh[x][y-1].top:0.);
        }
        for(auto& r:room) {
            r.centre/=r.volume;
            for(auto& s:r.part) {
                s.depth/=s.area;
                r.area+=s.area;
            }
            area+=r.area;
        }
        for(int i=0;i<2;++i) {
            auto& link=passage[i];
            for(int y=0;y<ny;++y) {
                const auto s=c.sectionAB((i?1.:-1.)*c.neck(i),(y+.5)*dv-1.);
                const double h=s.floor-s.roof;
                link.area+=dy*h;
                link.level+=dy*h*.5*(s.floor+s.roof);
                link.height+=dy*h*h;
            }
            link.level/=link.area;
            link.height/=link.area;
        }
        // Rays start uniformly in area on the disk. Stop at first material.
        // Use the same projection integrated over a cosine-weighted sky for IR.
        constexpr int samples=19;
        for(int k=0;k<rings;++k) for(int l=0;l<sectors;++l) {
            const double mu=(k+.5)/rings,phi=tau*l/sectors;
            const double tangent=sqrt(1.-mu*mu)/mu;
            const double ax=-cos(phi)*tangent/c.major,ay=-sin(phi)*tangent/c.minor;
            const double dz=1./sqrt(400./(c.depth*c.depth)+ax*ax/(du*du)+ay*ay/(dv*dv));
            for(int m=0;m<samples;++m) {
                const double rad=c.mouth*sqrt((m+.5)/samples);
                const double x0=rad*cos(2.39996323*m)/c.major,y0=rad*sin(2.39996323*m)/c.minor;
                int hit=faces+Wall;
                for(double z=dz*.5;z<=1.2*c.depth;z+=dz) {
                    const double a=x0+ax*z,b=y0+ay*z;
                    const int x=int((a+1.)/du),y=int((b+1.)/dv);
                    const int j=c.room(a);
                    hit=j*faces+Wall;
                    if(fabs(a)>=1. || fabs(b)>=1. || x>=nx || y>=ny) break;
                    const auto h=mesh[x][y];
                    if(z<h.top) { if(h.top-z<2.*dz) hit=j*faces+Ceiling; break; }
                    if(z>=h.bottom) { if(h.bottom>0.) hit=j*faces+Floor; break; }
                }
                rays[k][l][hit]+=1.f/samples;
                room[hit/faces].part[hit%faces].sky+=mouth*2.*mu/(sectors*rings*samples);
            }
        }
    }

    void beam(Fractions& out,const Cavern& c,Vec dir,double weight) const {
        const double mu=c.site.dot(dir);
        if(mu<=0.) return;
        const double u=positive(atan2(c.east.dot(dir),c.north.dot(dir))-c.azimuth)*sectors/tau;
        const double v=clamp(mu*rings-.5,0.,rings-1.);
        const int l=int(u)%sectors,k=int(v);
        for(int i=0;i<2;++i) for(int j=0;j<2;++j) {
            const auto& row=rays[std::min(k+i,rings-1)][(l+j)%sectors];
            const double f=weight*mu*(i?v-k:1.-(v-k))*(j?u-int(u):1.-(u-int(u)));
            for(int p=0;p<patches;++p) out[p]+=f*row[p];
        }
    }
};
inline const std::vector<Plan>& plans() {
    static const auto list=[] {
        std::vector<Plan> out;
        out.reserve(caveCount);
        for(const auto& cave:caverns()) out.emplace_back(cave);
        return out;
    }();
    return list;
}
} // namespace mars::cave
