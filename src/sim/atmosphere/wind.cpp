#include "wind.hpp"
#include "vertical.hpp"
#include <algorithm>
#include <numeric>
#include <limits>
#include <stdexcept>
#ifdef _MSC_VER
#include <execution>
#endif

namespace mars::wind {
namespace {
constexpr double angle=tau/gridW,dy=radius*angle;
// The face between two meridians has length dy. A parallel face
// shrinks with cos(latitude), vanishing exactly at the pole.
struct Row {
    double eastWidth,parallel,cosine,sine;
};
const auto rows=[] {
    std::array<Row,gridH> r{};
    for(int y=0;y<gridH;++y) {
        const double lat=tau*.25-(y+.5)*angle;
        const double turn=angle*sin(lat);
        r[y]={dy*cos(lat),y ? dy*sin(y*angle) : 0.,cos(turn),sin(turn)};
    }
    return r;
}();

// Geometry of pressure surfaces is constant, while their actual
// thickness and height are recomputed from each current atmosphere.
const auto ratios=[] {
    std::array<Wind,layerCount> v{};
    for(int j=0;j<layerCount;++j) {
        v[j].east=log(sigmaGrid.edge[j]/sigmaGrid.mid[j]);
        v[j].north=j+1<layerCount ? log(sigmaGrid.edge[j]/sigmaGrid.edge[j+1]) : 0.;
    }
    return v;
}();

template<int count,class Work>
void parallel(Work work) {
#ifdef _MSC_VER
    static const auto indices=[] {
        std::array<int,count> v{};
        std::iota(v.begin(),v.end(),0);
        return v;
    }();
    std::for_each(std::execution::par,indices.begin(),indices.end(),work);
#else
#ifdef _OPENMP
#pragma omp parallel for schedule(dynamic,1)
#endif
    for(int i=0;i<count;++i) work(i);
#endif
}

// Conservative tridiagonal pressure solve. In longitude retain both
// corner elements by carrying the dependence on the first unknown
// through the elimination, then close the periodic boundary.
struct Face {
    double left,right,width,stress;
    double flux,impulse;
};
struct RowSolve {
    double rhs,next,first;
};
template<int n>
void pressure(const Face* f,const double* area,const double* m,double* out) {
    RowSolve r[n];
    for(int i=1;i<n;++i) {
        const double lo=f[i-1].left;
        double diag=area[i]+f[i-1].right+f[i].left;
        double rhs=m[i]*area[i],first=i==1 ? lo : 0.;
        if(i>1) {
            diag-=lo*r[i-1].next;
            rhs+=lo*r[i-1].rhs;
            first+=lo*r[i-1].first;
        }
        if(i==n-1) first+=f[i].right;
        const double inv=1./diag;
        r[i]={rhs*inv,f[i].right*inv,first*inv};
    }
    for(int i=n-2;i>0;--i) {
        r[i].rhs+=r[i].next*r[i+1].rhs;
        r[i].first+=r[i].next*r[i+1].first;
    }
    out[0]=(m[0]*area[0]+f[0].right*r[1].rhs+f[n-1].left*r[n-1].rhs)/
        (area[0]+f[0].left+f[n-1].right-f[0].right*r[1].first-f[n-1].left*r[n-1].first);
    for(int i=1;i<n;++i) out[i]=r[i].rhs+r[i].first*out[0];
}

// Positive coefficients of the pressure force across a tilted
// interface. The exact isothermal hydrostatic state gives zero flux.
inline double bernoulli(double x) {
    if(fabs(x)<.01) return 1.-.5*x+x*x*(1./12.-x*x/720.);
    return x/expm1(x);
}

enum Item { Frozen=gasCount, Drops, East, North, Energy, Items };
using Packet=std::array<double,Items>;

// Each oriented face has just one signed mass flux. Advect its donor
// mixture, momentum and energy with the same fraction in every substep.
struct Trial {
    std::array<double,gasCount> gas;
    double drops,cloud,t;
    Wind v;
};
template<bool zonal>
bool attempt(std::vector<Column>& cells,const std::vector<Site>& sites,int line,double dt,const Batch::Scratch* fields) {
    constexpr int n=zonal ? gridW : gridH;
    auto id=[=](int i){return zonal ? line*gridW+i : (gridH-1-i)*gridW+line;};
    double area[n],base[n],height[n],m[n],after[n],thermal[n],phi[n],u[n];
    Face f[n]{};
    double work[n]{},heat[n]{},filter[n];
    Trial trial[layerCount][n];
    const auto& row=rows[zonal ? line : 0];
    const double dx=zonal ? row.eastWidth : dy;
    for(int i=0;i<n;++i) {
        const auto& s=sites[id(i)];
        area[i]=s.area;
        height[i]=base[i]=gravity*s.elevation;
    }
    for(int j=0;j<layerCount;++j) {
        const double centre=ratios[j].east;
        const double depth=ratios[j].north;
        for(int i=0;i<n;++i) {
            const auto& c=cells[id(i)];
            const auto& l=c.layers[j];
            if(zonal && fields) {
                m[i]=fields->mass[id(i)][j];
                thermal[i]=fields->input[id(i)].thermal[j];
                phi[i]=fields->output[id(i)].phi[j];
            } else {
                const Mixture mix(l.gas);
                m[i]=mix.mass;
                thermal[i]=gasConstant*l.temperature*mix.moles/mix.mass;
                phi[i]=height[i]+centre*thermal[i];
                height[i]+=depth*thermal[i];
            }
            u[i]=zonal ? c.wind[j].east : c.wind[j].north;
            const double wave=dt*sqrt(thermal[i]);
            filter[i]=area[i]*m[i]*wave/(dx+wave);
        }
        for(int i=0;i<(zonal ? n : n-1);++i) {
            const int k=i+1==n ? 0 : i+1;
            const double h=.5*(thermal[i]+thermal[k]);
            const double psi=(phi[k]-phi[i])/h;
            const double b=bernoulli(fabs(psi));
            const double speed=.5*(u[i]+u[k]);
            const double width=zonal ? dy : rows[gridH-i-1].parallel;
            const double acoustic=dt*h/dx;
            f[i].left=dt*width*(acoustic*(b+std::max(0.,-psi))+std::max(speed,0.));
            f[i].right=dt*width*(acoustic*(b+std::max(0.,psi))+std::max(-speed,0.));
            f[i].stress=.25*std::min(filter[i],filter[k])*(u[k]-u[i]);
            f[i].width=width;
        }
        pressure<n>(f,area,m,after);
        for(int i=0;i<(zonal ? n : n-1);++i) {
            const int k=i+1==n ? 0 : i+1;
            auto& e=f[i];
            const double speed=.5*(u[i]+u[k]);
            e.flux=e.left*after[i]-e.right*after[k];
            const double advect=speed*(speed>=0. ? after[i] : after[k]);
            e.impulse=(e.flux/(dt*e.width)-advect)*2./(after[i]+after[k]);
        }
        Packet parcels[2][n];
        double courant=0.;
        for(int i=0;i<n;++i) {
            const int prev=i ? i-1 : n-1;
            const double out=std::max(0.,f[i].flux)+std::max(0.,-f[prev].flux);
            const double in=std::max(0.,-f[i].flux)+std::max(0.,f[prev].flux);
            if(!(after[i]>0.)) return false;
            courant=std::max(courant,std::max(out/m[i],in/after[i])/area[i]);
            auto& c=cells[id(i)];
            const auto& l=c.layers[j];
            const double load=m[i]+l.cloud;
            Wind v=c.wind[j];
            // Interpolate normal face impulses back to cell centres.
            // Suppress the unresolved odd/even velocity mode at the
            // acoustic time scale of a cell, not at a fixed wind speed.
            // One shared impulse per face. At the two poles the
            // normal velocity vanishes by reflection.
            double stress=f[i].stress-f[prev].stress;
            if(!zonal && (i==0 || i==n-1)) stress-=.5*filter[i]*u[i];
            const double impulse=.5*(f[prev].impulse+f[i].impulse)*m[i]+stress/area[i];
            (zonal ? v.east : v.north)+=impulse/load;
            auto& p=parcels[0][i];
            for(int k=0;k<gasCount;++k) p[k]=l.gas[k];
            p[Frozen]=l.cloud-l.drops; p[Drops]=l.drops;
            p[East]=load*v.east; p[North]=load*v.north;
            // Pressure gradients on sigma surfaces include the expansion
            // of the layers below. Charge the mechanical work to the
            // hydrostatic column, not just its rarefied upper boundary.
            const double speed2=v.squared();
            work[i]+=.5*load*(speed2-c.wind[j].squared());
            p[Energy]=l.heat()+load*(base[i]+.5*speed2);
        }
        // The implicit wave solve does not limit transport speed.
        // Subcycle only the donor transfers to keep their sum below
        // the actual inventory at every stage. For draining cells use
        // N*m_final + out - in as the last donor denominator.
        if(!(courant<.9*(std::numeric_limits<int>::max()-1))) return false; // split the interval, never clip a flux
        const int steps=std::max(1,int(ceil(courant/.9)));
        auto* p=parcels[0];
        auto* q=parcels[1];
        for(int t=0;t<steps;++t) {
            double inverse[n];
            for(int i=0;i<n;++i)
                inverse[i]=1./((steps-t)*m[i]+t*after[i]);
            for(int i=0;i<n;++i) {
                const int prev=i ? i-1 : n-1,next=i+1==n ? 0 : i+1;
                const double a=f[prev].flux,b=f[i].flux;
                const double stay=1.-(std::max(-a,0.)+std::max(b,0.))*inverse[i]/area[i];
                const double w=std::max(a,0.)*inverse[prev]/area[i];
                const double e=std::max(-b,0.)*inverse[next]/area[i];
                // Interior donors normally have at most one incoming face.
                // Keep the addition order of all nonzero terms. For zonal
                // flow momentum is handled in the rotated basis below.
                constexpr int scalars=zonal ? East : Items;
                if(w==0.) {
                    for(int k=0;k<scalars;++k) q[i][k]=stay*p[i][k]+e*p[next][k];
                } else if(e==0.) {
                    for(int k=0;k<scalars;++k) q[i][k]=stay*p[i][k]+w*p[prev][k];
                } else {
                    for(int k=0;k<scalars;++k) q[i][k]=stay*p[i][k]+w*p[prev][k]+e*p[next][k];
                }
                if(zonal) {
                    q[i][Energy]=stay*p[i][Energy]+w*p[prev][Energy]+e*p[next][Energy];
                    const auto fromWest=rotate({p[prev][East],p[prev][North]},row.cosine,row.sine);
                    const auto fromEast=rotate({p[next][East],p[next][North]},row.cosine,-row.sine);
                    q[i][East]=stay*p[i][East]+w*fromWest.east+e*fromEast.east;
                    q[i][North]=stay*p[i][North]+w*fromWest.north+e*fromEast.north;
                }
            }
            std::swap(p,q);
        }
        for(int i=0;i<n;++i) {
            auto& l=trial[j][i];
            for(int k=0;k<gasCount;++k) l.gas[k]=p[i][k];
            l.drops=p[i][Drops];
            l.cloud=p[i][Frozen]+l.drops;
            const Mixture mix(l.gas);
            const double load=mix.mass+l.cloud;
            Wind& v=l.v;
            v={p[i][East]/load,p[i][North]/load};
            const double capacity=mix.capacity+l.cloud*soil::waterCp+l.drops*water::extra;
            l.t=(p[i][Energy]-load*(base[i]+.5*v.squared()))/capacity;
            if(!(l.t>0.)) return false;
            heat[i]+=capacity*l.t;
        }
    }
    for(int i=0;i<n;++i) if(!(heat[i]>work[i])) return false;
    for(int i=0;i<n;++i) {
        auto& c=cells[id(i)];
        const double ratio=1.-work[i]/heat[i];
        for(int j=0;j<layerCount;++j) {
            const auto& t=trial[j][i];
            c.layers[j]={t.gas,t.t*ratio,t.cloud,t.drops};
            c.wind[j]=t.v;
        }
    }
    return true;
}
template<bool zonal>
void sweep(std::vector<Column>& cells,const std::vector<Site>& sites,int line,double dt,const Batch::Scratch* fields) {
    // Reject a trial that would exhaust the donor's available heat.
    // Retry from the unmodified line, accounting for the full interval.
    double left=dt,step=dt;
    while(left>0.) {
        if(!attempt<zonal>(cells,sites,line,step,fields)) {
            step*=.5;
            if(!(left-step<left)) throw std::runtime_error("Atmospheric time resolution exhausted");
            continue;
        }
        // A successful fractional step changes the height profile.
        fields=nullptr;
        left-=step;
        step=std::min(2.*step,left);
    }
}

void drag(Column& c,double dt) {
    // Neutral log law over rough soil. Integrate quadratic drag
    // analytically, returning the work of friction as sensible heat.
    auto& l=c.layers[0];
    const Mixture mix(l.gas);
    auto& v=c.wind[0];
    const double dz=gasConstant*l.temperature/(gravity*mix.molar())*(-vertical::logDepth.edge[1]);
    constexpr double roughness=.01; // m, assumed aerodynamic roughness
    const double ratio=.4/log1p(.5*dz/roughness);
    const double before=v.squared();
    const double scale=1./(1.+dt*ratio*ratio*sqrt(before)/dz);
    v.east*=scale; v.north*=scale;
    l.temperature+=.5*(mix.mass+l.cloud)*(before-v.squared())/l.capacity();
}
// The device never writes into a Column. Verify the complete first batch,
// then perform finite checks throughout and audit a rotating sample. A
// failure discards the whole provisional field, including valid rows.
bool dispatch(Batch& batch) {
    auto& w=*batch.scratch;
    auto& header=w.input[cellCount];
    header={};
    std::copy(ratios.begin(),ratios.end(),header.v);
    co2::Times t;
    batch.status=batch.device->windFields(w.input,w.output,cellCount+1,t);
    batch.times.upload+=t.upload;
    batch.times.wait+=t.wait;
    batch.times.read+=t.read;
    if(t.compute>=0.) batch.times.compute=std::max(0.,batch.times.compute)+t.compute;
    if(batch.status!=co2::Status::ready) return false;
    batch.bytes+=16+(cellCount+1)*(sizeof(Input)+sizeof(Result));
    for(int i=0;i<cellCount;++i) {
        const auto& in=w.input[i];
        const auto& out=w.output[i];
        double h=in.base;
        const bool audit=!batch.certified || unsigned(i)%gridW==batch.audit;
        for(int j=0;j<layerCount;++j) {
            const Wind v=out.v[j];
            if(!std::isfinite(out.phi[j]) || !std::isfinite(v.east) || !std::isfinite(v.north)) {
                batch.status=co2::Status::invalid;
                return false;
            }
            if(audit) {
                const auto ref=j ? rotate(in.v[j],in.cosine,in.sine) : in.v[j];
                if(v.east!=ref.east || v.north!=ref.north ||
                   out.phi[j]!=h+ratios[j].east*in.thermal[j]) {
                    batch.status=co2::Status::invalid;
                    return false;
                }
                h+=ratios[j].north*in.thermal[j];
            }
        }
    }
    batch.certified=true;
    batch.audit=(batch.audit+1)%gridW;
    ++batch.completed;
    return true;
}
} // namespace

double advance(std::vector<Column>& cells,const std::vector<Site>& sites,double dt,Batch* batch) {
    const double half=.5*dt;
    double change[gridH]{},cosine[gridH],sine[gridH];
    if(batch && batch->status==co2::Status::ready && !batch->scratch) {
        batch->scratch.reset(new(std::nothrow) Batch::Scratch);
        if(!batch->scratch) batch->status=co2::Status::memory;
    }
    auto* w=batch && batch->status==co2::Status::ready ? batch->scratch.get() : nullptr;
    parallel<gridH>([&](int row){
        double potential=0.;
        const double rotation=(tau/sidereal)*sites[row*gridW].normal.z*dt;
        const double co=cosine[row]=cos(rotation),si=sine[row]=sin(rotation);
        for(int i=row*gridW;i<(row+1)*gridW;++i) {
            auto& c=cells[i];
            potential-=sites[i].area*gravity*sites[i].elevation*(Mixture(c.gas).mass+c.haze);
            c.wind[0]=rotate(c.wind[0],co,si);
            drag(c,half);
            if(!w) {
                for(int j=1;j<layerCount;++j) c.wind[j]=rotate(c.wind[j],co,si);
                continue;
            }
            auto& in=w->input[i];
            in.base=gravity*sites[i].elevation;
            in.cosine=co; in.sine=si;
            for(int j=0;j<layerCount;++j) {
                const auto& l=c.layers[j];
                const Mixture mix(l.gas);
                w->mass[i][j]=mix.mass;
                in.thermal[j]=gasConstant*l.temperature*mix.moles/mix.mass;
                in.v[j]=c.wind[j];
            }
        }
        change[row]=potential;
        if(!w) sweep<true>(cells,sites,row,dt,nullptr);
    });
    if(w) {
        const bool ok=dispatch(*batch);
        parallel<gridH>([&](int row){
            for(int i=row*gridW;i<(row+1)*gridW;++i) {
                auto& v=cells[i].wind;
                for(int j=1;j<layerCount;++j)
                    v[j]=ok ? w->output[i].v[j] : rotate(v[j],cosine[row],sine[row]);
            }
            sweep<true>(cells,sites,row,dt,ok ? w : nullptr);
        });
        if(!ok) batch->scratch.reset();
    }
    parallel<gridW>([&](int line){sweep<false>(cells,sites,line,dt,nullptr);});
    parallel<gridH>([&](int row){
        for(int i=row*gridW;i<(row+1)*gridW;++i) {
            auto& c=cells[i];
            for(auto& v:c.wind) v=rotate(v,cosine[row],sine[row]);
            drag(c,half);
            vertical::equilibrate(c,true);
            change[row]+=sites[i].area*gravity*sites[i].elevation*(Mixture(c.gas).mass+c.haze);
        }
    });
    return std::accumulate(change,change+gridH,0.);
}
} // namespace mars::wind
