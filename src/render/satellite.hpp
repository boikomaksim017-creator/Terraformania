#pragma once
#include "../view/terrain.hpp"
#include <algorithm>

namespace mars {
// The same 3D terrain and vertex normals feed the software rasterizer and
// the D3D triangle strips. Lengths in metres in the synchronous body frame.
struct MoonVertex {
    float x,y,z,tone,nx,ny,nz,pad;
    Vec position() const { return {x,y,z}; }
};
struct MoonMesh {
    static constexpr int rows=240,cols=rows*2,pitch=cols+1;
    std::vector<MoonVertex> vertices;
    static double noise(Vec p,unsigned seed) {
        const int x=int(floor(p.x)),y=int(floor(p.y)),z=int(floor(p.z));
        const double a=smooth(p.x-x),b=smooth(p.y-y),c=smooth(p.z-z);
        auto row=[&](int j,int k) {
            uint32_t hash=seed+uint32_t(x)+uint32_t(j)*7937u+uint32_t(k)*817049u;
            return ((1.-a)*mixBits(hash)+a*mixBits(hash+1))*(1./2147483648.)-1.;
        };
        return (1.-c)*((1.-b)*row(y,z)+b*row(y+1,z))+c*((1.-b)*row(y,z+1)+b*row(y+1,z+1));
    }
    explicit MoonMesh(int id):vertices((rows+1)*pitch) {
        const auto& moon=moons[id];
        struct Basin { Vec centre; double r; };
        std::vector<Basin> basins;
        // A broad Stickney-like depression and a finer, seeded population.
        if(!id) basins.push_back({radial(1.34,.23),.39});
        for(int i=0;i<320;++i) {
            unsigned seed=unsigned(3*i+id*1731);
            auto value=[](unsigned n){ return mixBits(n+3041)*(1./4294967296.); };
            basins.push_back({radial(tau*value(seed),asin(2.*value(seed+1)-1.)),
                              .021+.145*pow(value(seed+2),9.)});
        }
        for(int y=0;y<=rows;++y) for(int x=0;x<=cols;++x) {
            const Vec p=radial(tau*(x%cols)/cols,tau*(.5*y/rows-.25));
            const unsigned seed=3127+888*id;
            double h=.092*noise(p*2.7,seed)+.036*noise(p*6.,seed)+
                     .014*noise(p*13.,seed)+.006*noise(p*29.,seed);
            const double fine=noise(p*66.,seed);
            double shade=.94+.085*fine+.085*noise(p*17.,seed+7)+.11*noise(p*4.,seed+4);
            h+=.0023*fine;
            if(id) h=h*.68+.046*p.y*p.z-.044*p.x*p.x*p.y;
            else {
                const double groove=fabs(sin(99.*(p.z+.28*p.x+.06*noise(p*3.,seed))));
                h-=.003*smooth(1.-groove*2.)*smooth(.8+p.y);
            }
            for(const auto& pit:basins) {
                const double d2=2.*(1.-pit.centre.dot(p));
                if(d2>=1.96*pit.r*pit.r) continue;
                const double d=sqrt(fmax(0.,d2))/pit.r;
                const double bowl=1.-smooth((d-.18)/.83);
                const double rim=smooth(1.-fabs(d-1.)/.36);
                h+=pit.r*(.064*rim-.265*bowl);
                shade+=.12*rim-.16*bowl;
            }
            const Vec q=p*(1.+h);
            vertices[y*pitch+x]={float(q.x*moon.axes.x),float(q.y*moon.axes.y),
                float(q.z*moon.axes.z),float(shade),0,0,0,0};
        }
        for(int y=0;y<=rows;++y) for(int x=0;x<=cols;++x) {
            auto& v=vertices[y*pitch+x];
            auto at=[&](int u,int j) { return vertices[j*pitch+(u+cols)%cols].position(); };
            Vec n={0.,0.,y?1.:-1.};
            if(y && y<rows) n=unit(cross(at(x+1,y)+at(x-1,y)*(-1.),at(x,y+1)+at(x,y-1)*(-1.)));
            v.nx=float(n.x); v.ny=float(n.y); v.nz=float(n.z);
        }
    }
};
inline const MoonMesh& meshFor(int id) {
    if(id) { static const MoonMesh deimos(1); return deimos; }
    static const MoonMesh phobos(0); return phobos;
}
struct MoonView {
    Vec right,up,front,light;
    double scale,gain;
    MoonView(const Orbit& orbit,const Sun& sun,int w,int h) {
        const int id=orbit.target-1;
        const Sky sky(sun);
        const auto& moon=moons[id];
        const Vec a=unit(sky.centre[id]);
        const Vec pole=unit(cross(moon.point(0,sun.time),moon.point(tau*.25,sun.time)));
        const Vec b=cross(pole,a);
        light={a.dot(sun.dir),b.dot(sun.dir),pole.dot(sun.dir)};
        gain=sky.light(id)*sun.flux/590.;
        // The camera follows the body, even through the shadow of Mars.
        const double lon=orbit.longitude;
        front=radial(lon,orbit.latitude);
        right={-sin(lon),cos(lon),0.};
        up=cross(front,right);
        scale=.35*fmin(w,h)*orbit.zoom/moon.axes.x;
    }
};
inline void drawMoon(Surface& frame,const Orbit& orbit,const Sun& sun) {
    const MoonView camera(orbit,sun,frame.w,frame.h);
    const auto& mesh=meshFor(orbit.target-1);
    const size_t size=size_t(frame.w)*frame.h;
    std::fill_n(frame.pixels,size,0x030507u);
    std::vector<float> depth(size,-20000.f);
    struct Vertex { float x,y,z,g; };
    auto project=[&](const MoonVertex& v) {
        const Vec p=v.position(),n={v.nx,v.ny,v.nz};
        const double mu=fmax(0.,n.dot(camera.light)),view=fmax(0.,n.dot(camera.front));
        const double gain=.046+.82*sqrt(camera.gain*mu/(.32+.58*(mu+view)));
        return Vertex{float(frame.w*.5+camera.scale*camera.right.dot(p)),
                      float(frame.h*.5-camera.scale*camera.up.dot(p)),
                      float(camera.front.dot(p)),float(v.tone*gain)};
    };
    auto triangle=[&](Vertex a,Vertex b,Vertex c) {
        const float u=b.x-a.x,v=b.y-a.y,q=c.x-a.x,r=c.y-a.y,det=u*r-v*q;
        if(det<=0) return;
        const int x0=std::max(0,int(ceilf(std::min({a.x,b.x,c.x})-.5f)));
        const int x1=std::min(frame.w-1,int(floorf(std::max({a.x,b.x,c.x})-.5f)));
        const int y0=std::max(0,int(ceilf(std::min({a.y,b.y,c.y})-.5f)));
        const int y1=std::min(frame.h-1,int(floorf(std::max({a.y,b.y,c.y})-.5f)));
        for(int y=y0;y<=y1;++y) for(int x=x0;x<=x1;++x) {
            const float dx=x+.5f-a.x,dy=y+.5f-a.y;
            const float j=(dx*r-dy*q)/det,k=(dy*u-dx*v)/det,i=1.f-j-k;
            if(i<0 || j<0 || k<0) continue;
            const auto idx=size_t(y)*frame.w+x;
            const float z=i*a.z+j*b.z+k*c.z;
            if(z<=depth[idx]) continue;
            depth[idx]=z;
            const double g=i*a.g+j*b.g+k*c.g;
            auto channel=[&](int value){return Pixel(fmin(255.,value*g+.5));};
            frame.pixels[idx]=(channel(255)<<16)|(channel(233)<<8)|channel(214);
        }
    };
    Vertex lines[2][MoonMesh::pitch];
    for(int y=0;y<=MoonMesh::rows;++y) {
        auto row=lines[y%2],prior=lines[(y+1)%2];
        for(int x=0;x<MoonMesh::pitch;++x) {
            row[x]=project(mesh.vertices[y*MoonMesh::pitch+x]);
            if(y && x) {
                triangle(prior[x-1],row[x-1],prior[x]);
                triangle(prior[x],row[x-1],row[x]);
            }
        }
    }
}
} // namespace mars
