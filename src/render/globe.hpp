#pragma once
#include "orbits.hpp"
namespace mars {
inline Pixel pack(double r,double g,double b) {
    return (Pixel(saturate(r)*255+.5)<<16)|(Pixel(saturate(g)*255+.5)<<8)|Pixel(saturate(b)*255+.5);
}
inline Pixel globeColour(Vec p,double mu,const Sun& sun,const Sky& sky) {
    const auto m=atlas().sample(p);
    const double axial=fmax(.00001,sqrt(p.x*p.x+p.y*p.y));
    const Vec east{-p.y/axial,p.x/axial,0.},north{-p.z*p.x/axial,-p.z*p.y/axial,axial};
    const double light=p.dot(sun.dir);
    const double local=(light-m.east*east.dot(sun.dir)-m.north*north.dot(sun.dir))/
                        sqrt(1.+m.east*m.east+m.north*m.north);
    const double direct=fmax(0.,local)*smooth((light+.014)/.07);
    const double dust=smooth((light+.11)/.34);
    const double power=sqrt(((.63*direct+.37*direct/(mu+direct+.04))*sky.transmission(p)+.034*dust)*sun.flux/590.);
    const double air=pow(1.-mu,3.)*dust;
    const auto climate=fields.sample(p);
    if(fields.chart!=Chart::natural) {
        const double relief=clamp(.97-.19*m.east+.14*m.north,.73,1.08);
        return mix(0,legendColour(climate.value,fields.chart==Chart::balance),relief);
    }
    // Both visible deposits come from cell mass. MOLA slope and dust tone
    // modulate reflectance within the ice, never the positions of the caps.
    const double cover=climate.dry+(1.-climate.dry)*climate.ice;
    const double frost=cover*clamp(.89+.25*(m.tone-.85)+.055*climate.dry,.61,.985);
    const double mist=climate.haze*.1*dust;
    const double base=m.tone*(1.-frost);
    return pack(.015+mist+power*(base*.98+frost*.95)+.19*air,
                .019+mist+power*(base*.594+frost*.93)+.145*air,
                .026+mist+power*(base*.385+frost*.87)+.12*air);
}
inline void drawGlobe(Surface& frame,const Orbit& orbit,double seconds,ScaleMode mode=ScaleMode::ruler) {
    const GlobeView view(orbit,seconds,frame.w,frame.h);
    const Sun sun(seconds);
    const Sky sky(sun);
    if(orbit.target) drawMoon(frame,orbit,sun);
    else for(int y=0;y<frame.h;++y) {
        auto row=frame.pixels+size_t(y)*frame.w;
        const double v=(view.cy-y-.5)/view.r;
        for(int x=0;x<frame.w;++x) {
            const double u=(x+.5-view.cx)/view.r;
            double zz=1.-u*u-v*v;
            constexpr Pixel space=0x030507;
            if(zz<0) { row[x]=space; continue; }
            double mu=sqrt(zz);
            Vec p=view.right*u+view.up*v+view.front*mu;
            auto col=globeColour(p,mu,sun,sky);
            row[x]=mix(space,col,zz*view.r*.5);
        }
    }
    orbitMarks(frame,orbit,sun,mode,[&](int x,int y,int w,int h,Pixel col,unsigned a){
        for(int j=std::max(0,y);j<std::min(frame.h,y+h);++j)
            for(int i=std::max(0,x);i<std::min(frame.w,x+w);++i) {
                auto& dest=frame.pixels[size_t(j)*frame.w+i];
                dest=blend(dest,col,a);
            }
    });
}
} // namespace mars
