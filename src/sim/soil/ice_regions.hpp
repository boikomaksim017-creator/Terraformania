#pragma once
#include "../planet/grid.hpp"

namespace mars::soil {
// Approximate SHARAD footprints on the 3 degree grid. See data/STRATA.md
// for the maps, sampling assumptions and uncertainty. Only used at creation.
// Each nonzero cell gives the % of cell area occupied by the deposit.
// Rows run north to south, longitudes are east-positive.
struct Deposit {
    double coverage=0.,thickness=0.; // fraction, metres of ice-rich material
    double equivalent(double top,double bottom,double roof) const {
        const double overlap=std::max(0.,std::min(bottom,roof+thickness)-std::max(top,roof));
        return .70*coverage*overlap; // assumed ice fraction by volume within a deposit
    }
};
// Child cells inherit their 3 degree parent mask. Refining the climate
// does not create additional measured deposit boundaries.
static_assert(gridW/gridScale==120 && gridH/gridScale==60);
inline Deposit deposit(Vec normal) {
    const int cell=cellIndex(normal.longitude(),normal.latitude());
    const int west=3*((cell%gridW)/gridScale),north=90-3*(cell/gridW/gridScale);
    // Western Utopia, Stuurman et al. (2016). Higher occupancy in the
    // eastern part of the footprint where radar detections cluster.
    if(west>=69 && west<96 && north<=51 && north>36) {
        constexpr int mask[5][9]={
            { 0, 3, 8, 3, 0, 0, 0, 0, 0},
            { 5,22,32,55,66,59,12, 0, 0},
            { 0, 3,12,50,85,92,32,12, 6},
            { 0, 0, 0,17,60,55, 6, 0, 0},
            { 0, 0, 0, 3,10, 0, 0, 0, 0}
        };
        return {.01*mask[(51-north)/3][(west-69)/3],110.};
    }
    // Arcadia, NASA HL2 (2019), p. 2. Coarse bins of the mapped
    // isopachs, including the southward extension near 200 E.
    if(west>=186 && west<210 && north<=57 && north>33) {
        constexpr int mask[8][8]={
            { 0, 8, 5, 0, 0, 3, 5, 0},
            { 4,25,10, 3, 8,20,28, 4},
            { 5,38,61,23,51,74,73,18},
            {17,55,87,65,74,58,66,22},
            { 7,49,93,91,78,41,61,14},
            { 6,30,61,84,95,66,74,20},
            { 0, 9, 8,32,71,35,48, 7},
            { 0, 0, 0, 0, 5, 0, 0, 0}
        };
        constexpr int thickness[8][8]={
            { 0,15,15, 0, 0,15,15, 0},
            {15,30,30,15,15,30,30,15},
            {30,45,30,30,30,30,30,15},
            {30,45,45,30,30,45,45,30},
            {30,45,45,60,45,45,60,45},
            {30,45,60,60,45,60,60,45},
            { 0,45,45,45,60,45,60,45},
            { 0, 0, 0, 0,45, 0, 0, 0}
        };
        const int i=(57-north)/3,j=(west-186)/3;
        return {.01*mask[i][j],double(thickness[i][j])};
    }
    return {};
}
} // namespace mars::soil
