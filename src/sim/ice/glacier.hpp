#pragma once
#include "../planet/grid.hpp"

namespace mars {
// Measured polar pixels cover 1° longitude by 1/4° latitude. Subdivide
// each source pixel as needed for whole-tile ownership on refined grids.
// All children start at the same measured thickness, preserving volume.
constexpr int iceSplitY=gridScale==8 ? 2 : 1;
constexpr int iceW=radarW*gridScale,iceH=radarH*iceSplitY,iceSize=2*iceW*iceH;
constexpr int polarRows=7*gridScale;
static_assert(iceW%gridW==0 && iceH%polarRows==0);
constexpr double iceLon=deg/gridScale,iceStep=deg*.25/iceSplitY,iceDy=radius*iceStep;
inline int radarIndex(int i) {
    return (i/iceW/iceSplitY)*radarW+(i%iceW)/gridScale;
}
struct IceSite {
    int cell;
    double area,dx,outer,bed;
};
inline int eastOf(int i) { return i%iceW==iceW-1 ? i+1-iceW : i+1; }
inline int westOf(int i) { return i%iceW==0 ? i-1+iceW : i-1; }
inline const std::vector<IceSite>& iceGrid() {
    static const std::vector<IceSite> sites=[] {
        std::vector<IceSite> result(iceSize);
        const auto& terrain=atlas();
        for(int i=0;i<iceSize;++i) {
            const int row=i/iceW%iceH;
            const double a=(row+.5)*iceStep;
            const double lon=(i%iceW+.5)*iceLon;
            const double lat=(tau*.25-a)*(i<iceSize/2 ? 1 : -1);
            const double area=radius*radius*iceLon*2.*sin(a)*sin(.5*iceStep);
            const double surface=terrain.elevation(lon,lat);
            result[i]={cellIndex(lon,lat),area,radius*iceLon*sin(a),radius*iceLon*sin(a+.5*iceStep),
                       surface-terrain.polar[radarIndex(i)]};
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
    const double x=p.longitude()/iceLon-.5,y=clamp(r-.5,0.,iceH-1.);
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
    Glacier():h(iceSize) {
        const auto& radar=atlas().polar;
        for(int i=0;i<iceSize;++i) h[i]=radar[radarIndex(i)];
    }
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
    // Glen n=3, cold Paterson-Budd branch (Pa^-3 s^-1).
    // Use the resolved basal temperature instead of a prescribed gradient.
    static double mobility(double thickness,double t) {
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
        const int i=(p.z<0 ? iceSize/2 : 0)+row*iceW+int(p.longitude()/iceLon)%iceW;
        auto g=gradient(i);
        const double slope=hypot(g.east,g.out);
        const double v=mobility(depth(i,cells),cells[iceGrid()[i].cell].frost.water.t.back())*slope*slope*slope;
        return {v*year*1000.,positive(atan2(-g.east,p.z<0 ? -g.out : g.out))/deg};
    }
    void advance(std::vector<Column>& cells,double dt) {
        const auto& sites=iceGrid();
        // The small grid moves mass, the climate grid carries enthalpy.
        struct Carry { double prior=0.,mean=0.,in=0.,heat=0.; };
        std::vector<Carry> cargo(cellCount);
        for(int i=0;i<cellCount;++i) {
            const auto& c=cells[i];
            cargo[i].prior=c.waterDepth();
            cargo[i].mean=c.frost.water.mean(c.waterDepth());
        }
        auto send=[&](int from,int to,double volume) {
            if(from==to || !volume) return;
            cargo[to].in+=volume;
            cargo[to].heat+=volume*cargo[from].mean;
        };
        // Allocate the air model's already debited loss proportionally.
        // Transfer persistent excess frost to the sheet without a phase change.
        for(int i=0;i<iceSize;++i) {
            const auto& c=cells[sites[i].cell];
            h[i]=depth(i,cells)+fmax(0.,c.ice/densityIce-.5);
        }
        for(int i=0;i<cellCount;++i) {
            auto& c=cells[i];
            c.loss=0.;
            if(i<gridW*polarRows || i>=cellCount-gridW*polarRows)
                c.ice=fmin(c.ice,.5*densityIce);
        }
        std::vector<double> delta(iceSize),factor(iceSize);
        std::vector<Gradient> grad(iceSize);
        for(int i=0;i<iceSize;++i) if(h[i]>0.) {
            grad[i]=gradient(i);
            factor[i]=mobility(h[i],cells[sites[i].cell].frost.water.t.back())*h[i]*dt;
        }
        // Visit each internal face once. Flux is in m³, not metres.
        // Apportion an exhausted donor between simultaneous outflows.
        struct Flow { int from,to; double volume; };
        std::vector<Flow> edges;
        edges.reserve(2*iceSize);
        std::vector<double> demand(iceSize);
        auto face=[&](int i,int j,double distance,double width,bool east) {
            if(h[i]==0. && h[j]==0.) return;
            double slope=(sites[i].bed+h[i]-sites[j].bed-h[j])/distance;
            const int from=slope>0 ? i : j,to=from==i ? j : i;
            if(h[from]==0.) return;
            const double cross=east ? grad[from].out : grad[from].east;
            const double flux=factor[from]*fabs(slope)*(slope*slope+cross*cross)*width;
            demand[from]+=flux;
            edges.push_back({from,to,flux});
        };
        for(int i=0;i<iceSize;++i) {
            const auto& s=sites[i];
            face(i,eastOf(i),fmax(2000.,s.dx),iceDy,true);
            if(i/iceW%iceH+1<iceH) face(i,i+iceW,iceDy,s.outer,false);
        }
        for(const auto& edge:edges) {
            const int from=edge.from,to=edge.to;
            const double available=h[from]*sites[from].area;
            const double moved=edge.volume*(demand[from]>available ? available/demand[from] : 1.);
            delta[from]-=moved;
            delta[to]+=moved;
            send(sites[from].cell,sites[to].cell,moved);
        }
        for(int i=0;i<iceSize;++i) h[i]=fmax(0.,h[i]+delta[i]/sites[i].area);
        // All longitudes meet at one pole. The first ring has uniform area.
        for(int poleOffset:{0,iceSize/2}) {
            double total=0.;
            for(int j=0;j<iceW;++j) total+=h[poleOffset+j];
            double loss=0.,energy=0.;
            for(int j=0;j<iceW;++j) {
                const int k=poleOffset+j;
                const double excess=fmax(0.,h[k]-total/iceW)*sites[k].area;
                loss+=excess; energy+=excess*cargo[sites[k].cell].mean;
            }
            for(int j=0;j<iceW;++j) {
                const int k=poleOffset+j;
                if(loss>0. && h[k]<total/iceW) {
                    auto& row=cargo[sites[k].cell];
                    const double v=(total/iceW-h[k])*sites[k].area;
                    row.in+=v; row.heat+=v*energy/loss;
                }
                h[k]=total/iceW;
            }
        }
        collect(cells);
        for(int i=0;i<cellCount;++i) {
            auto& c=cells[i]; const auto& r=cargo[i];
            const double hNew=c.waterDepth();
            if(!hNew || (!r.in && hNew==r.prior)) continue;
            const double incoming=r.in/grid()[i].area;
            const double target=r.mean+(r.heat-r.mean*r.in)/(grid()[i].area*hNew);
            // Upwind transfer removes a representative sample of every
            // depth. Mix added heat with the surviving stratification.
            const double retained=fmax(0.,1.-incoming/hNew);
            auto& layer=c.frost.water;
            const double mean=layer.mean(hNew);
            for(double& t:layer.t) t=target+retained*(t-mean);
        }
    }
};
} // namespace mars
