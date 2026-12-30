#include "grid_suite.hpp"

int main(int argc,char** argv) {
    const bool warp=argc==2 && !std::strcmp(argv[1],"--column-warp");
    if(argc!=1 && !warp && !(argc==2 && !std::strcmp(argv[1],"--column-gpu"))) {
        std::fprintf(stderr,"Mars-Benchmark.exe [--column-gpu | --column-warp]\n");
        return 2;
    }
    return mars::bench::launch(true,warp,argc==1);
}
