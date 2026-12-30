#include "../src/view/terrain.hpp"
#include <cassert>
#include <cstdio>

int main() {
    using namespace mars;
    Relief terrain;
    // The survey samples are exact constraints. Check that the added field
    // also keeps the slope continuous at each sample and at the world seam.
    double maxError=0, maxSlopeJump=0, largestChange=0;
    for(int i=0;i<count;++i) {
        double x=i*step;
        double y=terrain.height(x);
        maxError=fmax(maxError,fabs(y-heights[i]));
        // A 1 cm probe now spans nearly a full cell of the finest band.
        // Compare local tangents using a much smaller distance.
        const double dx=.00001;
        double slopeA=(y-terrain.height(x-dx))/dx;
        double slopeB=(terrain.height(x+dx)-y)/dx;
        maxSlopeJump=fmax(maxSlopeJump,fabs(slopeB-slopeA));
        for(int j=1;j<=7;++j) {
            double sample=x+step*j/8.;
            double value=terrain.height(sample);
            assert(fabs(value-terrain.height(sample-length))<1e-6);
            assert(fabs(value-terrain.height(sample+length))<1e-6);
            largestChange=fmax(largestChange,fabs(value-measuredHeight(sample)));
        }
    }
    assert(maxError<1e-6 && maxSlopeJump<.001);
    assert(largestChange>5);
    Relief close(.001), medium(.1), far(2000.);
    double fineDetail=0;
    for(int j=-1000;j<=1000;++j) {
        double x=start+j*11.33;
        assert(close.height(x)==terrain.height(x));
        fineDetail=fmax(fineDetail,fabs(close.height(x)-medium.height(x)));
        assert(far.height(x)==measuredHeight(x));
    }
    assert(fineDetail>.01 && fineDetail<.2);
    printf("Checked %d anchors. Max error %.8f m, slope discontinuity estimate %.6f.\n",
           count,maxError,maxSlopeJump);
}
