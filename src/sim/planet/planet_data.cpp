#include "grid.hpp"
#include <memory>
#include <mutex>
#include <stdexcept>
#include <atomic>

namespace mars {
namespace {
std::unique_ptr<const PlanetData> owner;
std::atomic<const PlanetData*> published{nullptr};

std::vector<Site> makeGrid(const Atlas& data) {
    std::vector<Site> result(cellCount);
    const double da=tau/gridW;
    double total=0;
    for(int i=0;i<cellCount;++i) {
        double lon=da*(i%gridW+.5),lat=tau*.25-da*(i/gridW+.5);
        double z=0;
        {
            for(int u=-1;u<=1;++u) for(int v=-1;v<=1;++v)
                z+=data.elevation(lon+u*da/3.,lat+v*da/3.)/9.;
        }
        double a=radius*radius*da*(sin(lat+.5*da)-sin(lat-.5*da));
        double sum=0.,pixels=0.;
        {
            // At 960 x 480 a cell spans 1.5 TES pixels. Split each source
            // pixel into four constant subpixels so shared edges receive
            // exactly their strip area. Keep the 120 x 60 reduction order.
            constexpr int split=gridScale==8 ? 2 : 1;
            constexpr int span=Atlas::w*split/gridW;
            static_assert(span*gridH==Atlas::h*split);
            for(int v=0;v<span;++v) for(int u=0;u<span;++u) {
                const int j=(i/gridW)*span+v;
                const double strip=sin((j+.5)*tau/(Atlas::w*split));
                const auto value=data.inertia[data.idx(((i%gridW)*span+u)/split,j/split)];
                if(value) { sum+=value*strip; pixels+=strip; }
            }
        }
        // Reference hydrostatic distribution for the cold start only.
        const double weight=exp(-z/10700.);
        result[i]={radial(lon,lat),a,z,weight,pixels>0 ? sum/pixels : 207.};
        total+=weight*a;
    }
    for(auto& site:result) site.weight*=planetArea/total;
    return result;
}

template<class T> bool loadArray(ReadDataset read,Dataset id,std::vector<T>& dst,size_t count) {
    dst.resize(count);
    return read(id,dst.data(),count*sizeof(T));
}
} // namespace

bool initializePlanet(ReadDataset read) {
    static std::mutex guard;
    std::lock_guard<std::mutex> lock(guard);
    if(owner) return true;
    if(!read) return false;
    auto data=std::make_unique<PlanetData>();
    auto raw=std::make_unique<ir::Raw>();
    auto& terrain=data->terrain;
    if(!loadArray(read,Dataset::mola,terrain.samples,Atlas::w*Atlas::h) ||
       !loadArray(read,Dataset::polar,terrain.polar,radarSize) ||
       !loadArray(read,Dataset::inertia,terrain.inertia,Atlas::w*Atlas::h) ||
       !read(Dataset::spectra,raw.get(),sizeof(*raw))) return false;
    terrain.derive();
    data->spectra.derive(*raw);
    data->sites=makeGrid(terrain);
    owner=std::move(data);
    published.store(owner.get(),std::memory_order_release);
    return true;
}
const PlanetData& planetData() {
    const auto* data=published.load(std::memory_order_acquire);
    if(!data) throw std::logic_error("Planet data must be loaded before constructing a world");
    return *data;
}
const Atlas& atlas() { return planetData().terrain; }
const ir::Tables& ir::tables() { return planetData().spectra; }
} // namespace mars
