#pragma once
#include "grid.hpp"

namespace mars {
// Polar finite volumes, 1° longitude by 1/4° latitude. Rows run from
// each pole towards the equator. Every air cell owns exactly 3 x 12 tiles.
constexpr double iceStep=deg*.25, iceDy=radius*iceStep;
struct IceSite {
    int cell;
    double area,dx,outer,bed;
};
inline int eastOf(int i) { return i%iceW==iceW-1 ? i+1-iceW : i+1; }
inline int westOf(int i) { return i%iceW==0 ? i-1+iceW : i-1; }
inline const std::vector<IceSite>& iceGrid() {
    static const std::vector<IceSite> sites=[] {
        std::vector<IceSite> result(iceSize);
        for(int i=0;i<iceSize;++i) {
            const int row=i/iceW%iceH;
            const double a=(row+.5)*iceStep;
            const double lon=(i%iceW+.5)*deg;
            const double lat=(tau*.25-a)*(i<iceSize/2 ? 1 : -1);
            const double area=radius*radius*deg*2.*sin(a)*sin(.5*iceStep);
            const double surface=atlas.elevation(lon,lat);
            result[i]={cellIndex(lon,lat),area,radius*deg*sin(a),radius*deg*sin(a+.5*iceStep),
                       surface-atlas.polar[i]};
        }
        return result;
    }();
    return sites;
}

template<class Array>
inline double polarSample(const Array& value,Vec p) {
    if(fabs(p.z)<.93) return 0.;
    const double r=(tau*.25-fabs(p.latitude()))/iceStep;
    if(r>=iceH) return 0.;
    const double x=p.longitude()/deg-.5,y=clamp(r-.5,0.,iceH-1.);
    const int u=int(floor(x)),v=int(y),offset=p.z<0 ? iceSize/2 : 0;
    auto row=[&](int j) {
        const int i=offset+j*iceW+(u+iceW)%iceW;
        return (1.-(x-u))*value[i]+(x-u)*value[eastOf(i)];
    };
    return (1.-(y-v))*row(v)+(y-v)*row(v+1<iceH ? v+1 : v);
}

struct Glacier {
    // Metres of ice equivalent. Bed = original MOLA surface - radar thickness.
    std::vector<double> h;
    Glacier():h(atlas.polar.begin(),atlas.polar.end()) {}
    void collect(std::vector<Column>& cells) const {
        const auto& sites=iceGrid();
        for(auto& c:cells) c.bulk=c.fraction=0.;
        for(int i=0;i<iceSize;++i) if(h[i]>0.) {
            const int j=sites[i].cell;
            const double weight=sites[i].area/grid()[j].area;
            cells[j].bulk+=weight*h[i]*densityIce;
            cells[j].fraction+=weight*saturate(h[i]*densityIce);
        }
        for(auto& c:cells) c.fraction=fmin(1.,c.fraction);
    }
    double depth(int i,const std::vector<Column>& cells) const {
        const auto& c=cells[iceGrid()[i].cell];
        return c.bulk>0 ? h[i]*(1.-c.loss/c.bulk) : 0.;
    }
    // Depth-averaged deformational speed = mobility * |grad s|^3, m/s.
    // Glen n=3, cold Paterson-Budd branch (Pa^-3 s^-1). Effective
    // ice temperature uses a 6 K/km gradient and a slowly varying boundary.
    static double mobility(double thickness,double core) {
        const double t=clamp(core+.006*thickness,120.,250.);
        const double a=3.615e-13*exp(-60000./(gasConstant*t));
        const double load=densityIce*gravity*thickness;
        return .4*a*load*load*load*thickness;
    }
    struct Gradient { double east,out; };
    Gradient gradient(int i) const {
        const int y=i/iceW%iceH;
        auto surface=[&](int k) { return iceGrid()[k].bed+h[k]; };
        const int a=y ? i-iceW : i,b=y+1<iceH ? i+iceW : i;
        // Suppress meridian convergence noise below the terrain footprint.
        return {(surface(eastOf(i))-surface(westOf(i)))/(2.*fmax(2000.,iceGrid()[i].dx)),
                (surface(b)-surface(a))/(a==i || b==i ? iceDy : 2.*iceDy)};
    }
    struct Motion { double mmPerYear,bearing; };
    Motion motion(Vec p,const std::vector<Column>& cells) const {
        const int row=int((tau*.25-fabs(p.latitude()))/iceStep);
        if(row>=iceH) return {};
        const int i=(p.z<0 ? iceSize/2 : 0)+row*iceW+int(p.longitude()/deg)%iceW;
        auto g=gradient(i);
        const double slope=hypot(g.east,g.out);
        const double v=mobility(depth(i,cells),cells[iceGrid()[i].cell].core)*slope*slope*slope;
        return {v*year*1000.,positive(atan2(-g.east,p.z<0 ? -g.out : g.out))/deg};
    }
    void advance(std::vector<Column>& cells,double dt) {
        const auto& sites=iceGrid();
        // Allocate the air model's already debited loss proportionally.
        // Transfer persistent excess frost to the sheet without a phase change.
        for(int i=0;i<iceSize;++i) {
            const auto& c=cells[sites[i].cell];
            h[i]=depth(i,cells)+fmax(0.,c.ice/densityIce-.5);
        }
        for(int i=0;i<cellCount;++i) {
            auto& c=cells[i];
            c.loss=0.;
            if(i<gridW*7 || i>=cellCount-gridW*7)
                c.ice=fmin(c.ice,.5*densityIce);
        }
        std::vector<double> delta(iceSize),factor(iceSize);
        std::vector<Gradient> grad(iceSize);
        for(int i=0;i<iceSize;++i) if(h[i]>0.) {
            grad[i]=gradient(i);
            factor[i]=mobility(h[i],cells[sites[i].cell].core)*h[i]*dt;
        }
        // Visit each internal face once. Flux is in m³, not metres.
        // Upwind stock and a per-face limiter prevent negative thickness.
        auto face=[&](int i,int j,double distance,double width,bool east) {
            if(h[i]==0. && h[j]==0.) return;
            double slope=(sites[i].bed+h[i]-sites[j].bed-h[j])/distance;
            const int from=slope>0 ? i : j,to=from==i ? j : i;
            if(h[from]==0.) return;
            const double cross=east ? grad[from].out : grad[from].east;
            const double flux=factor[from]*fabs(slope)*(slope*slope+cross*cross)*width;
            const double moved=fmin(.24*h[from]*sites[from].area,flux);
            delta[from]-=moved;
            delta[to]+=moved;
        };
        for(int i=0;i<iceSize;++i) {
            const auto& s=sites[i];
            face(i,eastOf(i),fmax(2000.,s.dx),iceDy,true);
            if(i/iceW%iceH+1<iceH) face(i,i+iceW,iceDy,s.outer,false);
        }
        for(int i=0;i<iceSize;++i) h[i]+=delta[i]/sites[i].area;
        // All longitudes meet at one pole. The first ring has uniform area.
        for(int poleOffset:{0,iceSize/2}) {
            double total=0.;
            for(int j=0;j<iceW;++j) total+=h[poleOffset+j];
            for(int j=0;j<iceW;++j) h[poleOffset+j]=total/iceW;
        }
        collect(cells);
    }
};
} // namespace mars
