#pragma once
#include "radiation.hpp"
#include "solar_table.hpp"

namespace mars::optics {
// Vertical visible extinction (0.455–0.714 µm). No geometric cloud
// fraction is inferred from condensate in a horizontally uniform layer.
inline double depth(const Stratum& l) {
    return (l.cloud-l.drops)*iceExtinction[4]+l.drops*dropExtinction[4];
}
inline double depth(const Column& c) {
    double sum=0.;
    for(const auto& l:c.layers) sum+=depth(l);
    return sum;
}
using Layers=std::array<double,layerCount>;
struct Sunlight {
    Layers heating{};
    double ground=0.,direct=0.,reflected=0.,air=0.;
};

// Hemispheric two-stream solution of a homogeneous absorbing and
// scattering slab. Use the scaled exponential form to avoid overflow.
// a = absorption depth; s = transport backscatter depth.
struct Slab { double t,r,loss; };
inline Slab slab(double a,double s,double path,double k) {
    const double z=k*path;
    const double e=exp(-z);
    const double d=z<1.e-5 ? path*(1.-z+2.*z*z/3.) : .5*(1.-e*e)/k;
    const double den=.5*(1.+e*e)+(a+s)*d;
    return {e/den,s*d/den,(.5*(1.-e)*(1.-e)+a*d)/den};
}

inline Slab slab(double a,double s,double path) {
    return slab(a,s,path,sqrt(a*(a+2.*s)));
}

// Equivalent band optical depth for the whole column. Distribute by
// species mass, preserving line saturation across layer boundaries.
using Band=std::array<double,solar::bands>;
inline Band line(int id,double mass,double broadening) {
    const double bin=(log2(mass)+24.)/3.;
    const int j=int(clamp(bin,0.,solar::paths-2));
    const double f=saturate(bin-j);
    const double scale=bin<0. ? mass*0x1p24 : bin>solar::paths-1 ? mass*0x1p-18 : 1.;
    Band out;
    for(int b=0;b<solar::bands;++b) {
        const auto& table=solar::attenuation[id];
        const double low=table[0][j][b]*(1.-f)+table[0][j+1][b]*f;
        const double high=table[1][j][b]*(1.-f)+table[1][j+1][b]*f;
        out[b]=scale*(low+(high-low)*broadening);
    }
    return out;
}

inline Sunlight solve(const Column& c,double flux,double mu,double albedo) {
    Sunlight out;
    if(!(flux>0. && mu>0.)) return out;
    // Effective slant length through a spherical shell one scale height
    // thick. Rationalisation avoids subtracting two planetary radii.
    const Mixture mix(c.gas);
    const double h=gasConstant*c.air/(gravity*mix.molar()*radius);
    const double path=(2.+h)/(sqrt(mu*mu+h*(2.+h))+mu);
    const double broadening=saturate(log(mix.pressure()/600.)/log(50000./300.));
    Band gas[layerCount]{};
    for(int i=0;i<8;++i) {
        const auto id=ir::lineGas[i];
        const double mass=c.gas[id];
        if(mass<=0.) continue;
        const auto optical=line(i,mass*path,broadening);
        for(int j=0;j<layerCount;++j) {
            const double weight=c.layers[j].gas[id]/(mass*path);
            for(int b=0;b<solar::bands;++b) gas[j][b]+=weight*optical[b];
        }
    }
    // Reference molecular scattering cross sections at 532 nm,
    // units 10^-31 m²/molecule, in Gas order. See data/CLOUDS.md.
    constexpr double sigma[]={13.2,5.3,4.6,4.66,6.7,4.0,1.3,12.4,10.8,10.,27.};
    static_assert(sizeof(sigma)/sizeof(double)==gasCount);
    Layers ray{};
    for(int j=0;j<layerCount;++j)
        for(int k=0;k<gasCount;++k)
            ray[j]+=c.layers[j].gas[k]*(sigma[k]*6.02214076e-8/gases[k].molar);

    double assigned=0.;
    for(int b=0;b<solar::bands;++b) {
        const double input=b+1==solar::bands ? flux-assigned : flux*solar::fraction[b];
        assigned+=input;
        // Add the layers from below, including all repeated reflections
        // between the surface and clouds. Upgoing light is diffuse.
        double reflect=albedo,directDepth=0.;
        Layers transmission{},loss{};
        for(int j=0;j<layerCount;++j) {
            const auto& l=c.layers[j];
            const double ice=l.cloud-l.drops;
            const double a=gas[j][b]+ice*iceAbsorption[b]+l.drops*dropAbsorption[b];
            const double r=ray[j]*solar::rayleigh[b];
            const double s=.5*(r+ice*iceTransport[b]+l.drops*dropTransport[b]);
            directDepth+=gas[j][b]+r+ice*iceExtinction[b]+l.drops*dropExtinction[b];
            const double k=sqrt(a*(a+2.*s));
            const auto down=slab(a,s,path,k),up=slab(a,s,1.66,k);
            transmission[j]=down.t/(1.-reflect*up.r);
            const double returning=reflect*transmission[j];
            loss[j]=down.loss+returning*up.loss;
            reflect=down.r+returning*up.t;
        }
        out.reflected+=input*reflect;
        out.direct+=input*exp(-path*directDepth);
        double light=input;
        for(int j=layerCount-1;j>=0;--j) {
            out.heating[j]+=light*loss[j];
            light*=transmission[j];
        }
        out.ground+=light;
    }
    for(double q:out.heating) out.air+=q;
    return out;
}
// Shared by the adaptive step estimate and the thermal solve. Rebuild
// after each phase change, because exposed rock and albedo can change.
struct Lighting {
    thermal::Outgoing rocks;
    double albedo;
    Sunlight solar;
    Lighting(const Column& c,double flux,double mu)
        :rocks(c.footprint()),albedo(c.albedo(rocks)),solar(solve(c,flux,mu,albedo)) {}
};

struct Diagnostics {
    double cloud=0.,net=0.,surface=0.,absorbed=0.,reflected=0.,outgoing=0.;
    Layers layer{},depth{};
};
inline Diagnostics diagnose(const Column& c,double flux,double mu) {
    Diagnostics d;
    const auto sw=solve(c,flux,mu,c.albedo());
    ir::Radiation lw(c,Mixture(c.gas));
    lw.downward(c,0.);
    const double share=c.dry>0. ? 0. : c.meltArea();
    const double emission=ir::emissivity*((1.-share)*ir::flux(c.ground)+share*ir::flux(c.glacierT));
    lw.upward(c,emission,0.);
    d.absorbed=sw.ground*(1.-c.albedo());
    d.surface=d.absorbed+lw.toGround()-emission;
    d.reflected=sw.reflected;
    d.outgoing=lw.space;
    d.net=flux-d.reflected-d.outgoing;
    for(int j=0;j<layerCount;++j) {
        d.layer[j]=sw.heating[j]+lw.heating[j];
        d.depth[j]=depth(c.layers[j]);
        d.cloud+=d.depth[j];
    }
    return d;
}
} // namespace mars::optics
