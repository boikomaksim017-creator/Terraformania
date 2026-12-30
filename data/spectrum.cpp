// Offline only. Sample Voigt lines on a regular 0.002 cm^-1 grid.
// Use a geometric mesh in the wings (<= 5% change in distance between
// samples), and range addition on a segment tree to avoid subtracting
// strong line cores from much weaker neighbours.
#include <algorithm>
#include <cmath>
#include <cstdio>
#include <vector>

#ifdef SOLAR
constexpr int size=1<<24, samples=15000000;
#else
constexpr int size=1<<21, samples=1250000;
#endif
constexpr double step=.002, pi=3.141592653589793;
std::vector<double> tree(2*size);
void add(int a,int b,double value) {
    for(a+=size,b+=size;a<b;a/=2,b/=2) {
        if(a%2) tree[a++]+=value;
        if(b%2) tree[--b]+=value;
    }
}
int main() {
    double wn,strength,energy,width,exponent;
    struct Line { double wn,strength,energy,width,exponent; };
    std::vector<Line> lines;
    double m,q;
    if(scanf("%lf%lf",&m,&q)!=2) return 1;
    while(scanf("%lf%lf%lf%lf%lf",&wn,&strength,&energy,&width,&exponent)==5)
        lines.push_back({wn,strength,energy,width,exponent});
    if(lines.empty()) return 2;
#ifdef SOLAR
    for(auto ref:{std::pair<double,double>{220.,300.},{280.,50000.}}) {
        const double t=ref.first,p=ref.second;
#else
    for(double t:{120.,170.,220.,270.,330.,420.}) for(double p:{1.,20.,200.,2000.,20000.,200000.}) {
#endif
        std::fill(tree.begin(),tree.end(),0.);
        for(auto l:lines) {
            // HITRAN line strength with rigid rotor partition function ratio.
            double s=l.strength*pow(296/t,q)*exp(-1.438776877*l.energy*(1/t-1./296))
                *expm1(-1.438776877*l.wn/t)/expm1(-1.438776877*l.wn/296);
            // Thompson-Cox-Hastings pseudo-Voigt, FWHM in inverse cm.
            double g=2*l.wn*sqrt(2*log(2.)*8.314462618*t/m)/299792458.;
            double h=2*l.width*p/101325.*pow(296/t,l.exponent);
            double w=pow(g*(g*(g*(g*(g+2.69269*h)+2.42843*h*h)+4.47163*h*h*h)
                     +.07842*h*h*h*h)+h*h*h*h*h,.2);
            double r=h/w, eta=r*(1.36603+r*(-.47719+.11116*r));
            double a=eta*2/(pi*w), b=(1-eta)*sqrt(4*log(2.)/pi)/w;
            int center=int(l.wn/step);
            for(int dir:{-1,1}) {
                for(int d=0;d<int(25/step);) {
                    int n=std::min(int(25/step)-d,std::max(1,d/20));
                    int start=dir==1?center+d:center-d-n;
                    double z=2*((start+.5*n)*step-l.wn)/w;
                    double val=a/(1+z*z)+(fabs(z)<12?b*exp(-log(2.)*z*z):0.);
                    if(start<samples && start+n>0)
                        add(std::max(0,start),std::min(start+n,samples),val*s);
                    d+=n;
                }
            }
        }
        for(int i=1;i<size;++i) {
            tree[i*2]+=tree[i]; tree[i*2+1]+=tree[i];
        }
        if(fwrite(tree.data()+size,sizeof(double),samples,stdout)!=samples) return 3;
    }
}
