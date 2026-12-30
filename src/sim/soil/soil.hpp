#pragma once
#include "strata.hpp"
#include <cmath>

namespace mars::soil {
// Depth below the local surface (m). Node 0 lives in Column::ground.
// Material assumptions, sources and boundary conditions: data/SOIL.md.
constexpr double z[]={0.,.002,.005,.01,.017,.025,.035,.05,.06,.07,.08,.09,.10,
                     .115,.13,.15,.18,.23,.29,.35,.41,.5,
                     .75,1.,1.5,2.,3.,5.,8.,12.,20.,32.,50.,80.,120.,200.,320.,500.};
constexpr int n=int(sizeof(z)/sizeof(z[0]))-1;
constexpr int tenCm=12;
static_assert(z[tenCm]==.10);
constexpr double geothermal=.019; // W/m² upward, Parro et al. (2017)
using Nodes=std::array<double,n+1>;
struct Profile {
    std::array<double,n> t{};
    Profile() { t.fill(210.); }
    double& at(int i) { return t[i-1]; } // 1..n
    double at(int i) const { return t[i-1]; }
    bool valid() const {
        for(double v:t) if(!(v>0. && v<2000.)) return false;
        return true;
    }
};

static_assert(first[beds]==n+1);
constexpr double face(int i) { return !i ? 0. : i>n ? z[n] : .5*(z[i]+z[i-1]); }
constexpr double width(int j) { return face(first[j+1])-face(first[j]); }
constexpr double dz(int i) { return face(i+1)-face(i); }
constexpr auto indexByNode=[] {
    std::array<int,n+1> table{};
    for(int i=0;i<=n;++i) table[i]=bedAt(i);
    return table;
}();
constexpr int layer(double depth) {
    int i=0;
    while(i+1<beds && depth>=face(first[i+1])) ++i;
    return i;
}
inline bool Strata::valid() const {
    for(int j=0;j<beds;++j) if(!bed[j].valid(width(j))) return false;
    return stone>0. && stone<2000. && exposure>0. && exposure<1. &&
           calibration>0. && std::isfinite(calibration) && drive<(1u<<(beds-1)) &&
           work>=0. && std::isfinite(work);
}
// Homogeneous reference for the analytic half-space tests.
constexpr Nodes capacities() {
    Nodes result{};
    for(int i=1;i<=n;++i) {
        const double cv=z[i]<=.5 ? 1.e6 : z[i]<=3. ? 1.5e6 : 2.16e6; // J/(m³ K)
        const double half=.5*cv*(z[i]-z[i-1]);
        result[i-1]+=half;
        result[i]+=half;
    }
    return result;
}
constexpr auto capacity=capacities(); // J/(m² K)

struct Medium {
    Nodes k; // conductance of interval above node i, W/(m² K)
    Nodes heat;
    std::array<double,beds> conductivity{};
    explicit Medium(double inertia,double dry=0.,double frost=0.,double cover=0.,double sheet=0.,
                    const Strata* strata=nullptr) {
        if(strata) {
            for(int j=0;j<beds;++j) {
                const auto& b=strata->bed[j];
                const double cv=b.capacity()/width(j);
                for(int i=first[j];i<first[j+1];++i) heat[i]=cv*dz(i);
                const double contact=j<5 ? inertia*inertia*strata->calibration : 1.;
                conductivity[j]=contact*b.matrixK(width(j))+(2.4*b.ice()/rhoIce+.6*b.liquid/1000.)/width(j);
            }
        } else heat=capacity;
        const double loose=inertia*inertia/1.e6;
        for(int i=1;i<=n;++i) {
            const double dz=z[i]-z[i-1];
            double solid=z[i]<=.5 ? loose : z[i]<=3. ? .30 : 2.;
            if(strata) {
                const int a=indexByNode[i-1],b=indexByNode[i];
                solid=a==b ? conductivity[a] : 2./(1./conductivity[a]+1./conductivity[b]);
            }
            if(z[i-1]>=dry+frost+sheet) { k[i]=solid/dz; continue; }
            // Series resistance within each material stack, parallel paths
            // on the glaciated and bare fractions of a cell.
            const double co2=fmax(0.,fmin(z[i],dry)-z[i-1]);
            auto path=[&](double h) {
                const double ice=fmax(0.,fmin(z[i],dry+frost+h)-fmax(z[i-1],dry));
                return 1./(co2/.56+ice/2.4+fmax(0.,dz-ice-co2)/solid);
            };
            k[i]=(1.-cover)*path(0.)+cover*path(sheet);
        }
    }

    // Steady geothermal gradient plus the shallow anomaly inherited
    // from old saves. No history of the daily wave exists in those saves.
    void seed(Profile& p,double core,double shallow) const {
        double resistance=0.;
        for(int i=1;i<=n;++i) {
            resistance+=1./k[i];
            const double weight=i<=tenCm ? 1. : fmax(0.,(1.-z[i])/(1.-z[tenCm]));
            p.at(i)=core+(shallow-core)*weight+geothermal*resistance;
        }
    }
};

// A device factorization supplies the reciprocal pivot of each row.
// Two Newton corrections square its relative error twice. Check the
// actual FP64 pivot, since excavation or a cave may have changed a row.
inline double reciprocal(double pivot,const float* guess,int row) {
    if(guess) {
        double x=guess[row];
        const double error=1.-pivot*x;
        if(std::abs(error)<1.e-5) {
            x+=x*error;
            x+=x*(1.-pivot*x);
            return x;
        }
    }
    return 1./pivot;
}

// Backward Euler for C dT/dt = div(k grad T). Eliminate the deep nodes
// first so that the atmosphere solves against the *new* surface heat flux
// source - load*T_surface. Recover each node once the surface is known.
struct Step {
    Nodes offset,slope;
    double source=geothermal,load=0.;
    Step(const Medium& m,const Profile& p,double dt,const float* pivots=nullptr) {
        for(int i=n;i>=1;--i) {
            const double storage=m.heat[i]/dt;
            const double inv=reciprocal(storage+load+m.k[i],pivots,i-1);
            offset[i]=(storage*p.at(i)+source)*inv;
            slope[i]=m.k[i]*inv;
            source=m.k[i]*offset[i];
            load=slope[i]*(storage+load);
        }
    }
    void finish(Profile& p,double surface) const {
        for(int i=1;i<=n;++i) {
            surface=offset[i]+slope[i]*surface;
            p.at(i)=surface;
        }
    }
};

// Linear interpolation in depth for the rock around a cavern. The
// transpose weights deposit the exchanged energy back in the same nodes.
struct Contact {
    int a=1;
    double weight;
    explicit Contact(double depth) {
        while(a<n-1 && z[a+1]<depth) ++a;
        weight=(depth-z[a])/(z[a+1]-z[a]);
    }
    double temperature(const Profile& p) const {
        return (1.-weight)*p.at(a)+weight*p.at(a+1);
    }
    double inverseCapacity(const Nodes& heat) const {
        return (1.-weight)*(1.-weight)/heat[a]+weight*weight/heat[a+1];
    }
    void add(Profile& p,double joules,const Nodes& heat) const {
        p.at(a)+=(1.-weight)*joules/heat[a];
        p.at(a+1)+=weight*joules/heat[a+1];
    }
};
} // namespace mars::soil
