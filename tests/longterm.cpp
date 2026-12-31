#include "../src/platform/resources.hpp"
#include "../src/platform/replace.hpp"
#include "../src/storage/format.hpp"
#include "longterm_metrics.hpp"
#include <charconv>
#include <chrono>
#include <fstream>
#include <iostream>

namespace mars::longterm {
namespace fs=std::filesystem;
constexpr char usage[]=
    "Mars-Longterm <каталог> [--years 1|5|10|50|100] [--reference-minutes 30|60] [--chunks N] [--resume]";
constexpr char stateName[]="pair.bin",csvName[]="drift.csv";

struct Options {
    fs::path directory;
    unsigned years=0,minutes=0,chunks=0;
    bool resume=false;
    Options(int argc,char** argv) {
        if(argc<2 || !*argv[1] || !strncmp(argv[1],"--",2)) throw std::runtime_error(usage);
        directory=argv[1];
        for(int i=2;i<argc;++i) {
            const std::string option=argv[i];
            if(option=="--resume" && !resume) { resume=true; continue; }
            unsigned* value=option=="--years" ? &years : option=="--reference-minutes" ? &minutes :
                            option=="--chunks" ? &chunks : nullptr;
            if(!value || *value || ++i==argc) throw std::runtime_error(usage);
            const auto* end=argv[i]+strlen(argv[i]);
            const auto parsed=std::from_chars(argv[i],end,*value);
            if(parsed.ec!=std::errc{} || parsed.ptr!=end || !*value) throw std::runtime_error(usage);
        }
        if((years && !milestone(years)) || (minutes && minutes!=30 && minutes!=60))
            throw std::runtime_error(usage);
    }

    void checkDirectory() const {
        if(!resume) fs::create_directories(directory);
        if(!fs::is_directory(fs::symlink_status(directory))) throw std::runtime_error("Нужен отдельный каталог");
        for(const auto& item:fs::directory_iterator(directory)) {
            const auto name=item.path().filename().u8string();
            const auto owned=[&](const std::string& base) {
                return name==base || (name.find(base+".")==0 && name.substr(name.size()-4)==".tmp");
            };
            if(!resume || !(owned(stateName) || owned(csvName)) ||
               !fs::is_regular_file(item.symlink_status()) || fs::hard_link_count(item.path())!=1)
                throw std::runtime_error("Для нового опыта нужен пустой каталог, для продолжения укажите --resume");
        }
    }
};

// One atomic commit for both trajectories and all completed season rows.
// Partial measurements never enter the history. Resuming at an arbitrary
// chunk boundary must produce the same file as an uninterrupted run.
struct Experiment {
    Save reference,calendar=reference;
    const Budget initial=reference.world.climate.budget();
    unsigned seasons=0,years=1,minutes=60;
    std::string history=heading;
    static constexpr uint32_t protocol=0x31544c54u; // TLT1
    static constexpr size_t fixed=2*storage::bytes+5*sizeof(uint32_t);
    static constexpr size_t capacity=8*1024*1024;

    void checkpoint(const fs::path& directory) const {
        std::vector<char> pair,image;
        pair.reserve(fixed+history.size());
        auto put=[&](uint32_t v) {
            const auto* p=reinterpret_cast<const char*>(&v);
            pair.insert(pair.end(),p,p+sizeof(v));
        };
        put(protocol); put(seasons); put(years); put(minutes);
        for(const auto* save:{&reference,&calendar}) {
            if(!storage::encode(*save,image)) throw std::runtime_error("Ошибка проверки состояния мира");
            pair.insert(pair.end(),image.begin(),image.end());
        }
        pair.insert(pair.end(),history.begin(),history.end());
        put(0);
        const uint32_t hash=storage::checksum(pair);
        memcpy(pair.data()+pair.size()-sizeof(hash),&hash,sizeof(hash));
        if(pair.size()>fixed+capacity || !storage::replaceFile(directory/stateName,pair))
            throw std::runtime_error("Ошибка записи контрольной точки");
    }

    bool restore(const fs::path& directory) {
        std::ifstream in(directory/stateName,std::ios::binary|std::ios::ate);
        const auto size=std::streamoff(in.tellg());
        if(size<std::streamoff(fixed) || size>std::streamoff(fixed+capacity)) return false;
        std::vector<char> pair(static_cast<size_t>(size));
        in.seekg(0);
        if(!in.read(pair.data(),size) || in.peek()!=std::char_traits<char>::eof()) return false;
        auto get=[&](size_t offset) {
            uint32_t v;
            memcpy(&v,pair.data()+offset,sizeof(v));
            return v;
        };
        const auto end=pair.size()-sizeof(uint32_t);
        if(get(0)!=protocol || get(end)!=storage::checksum(pair)) return false;
        seasons=get(4); years=get(8); minutes=get(12);
        if(!milestone(years) || seasons>4*years || (minutes!=30 && minutes!=60)) return false;
        auto offset=4*sizeof(uint32_t);
        for(auto* save:{&reference,&calendar}) {
            const auto first=pair.data()+offset;
            if(!storage::decode(std::vector<char>(first,first+storage::bytes),*save)) return false;
            offset+=storage::bytes;
        }
        const auto& w=reference.world;
        if(!w.ticks || w.ticks!=calendar.world.ticks || w.ticks>uint64_t(ceil(years*year/6.))) return false;
        if(seasons!=4*unsigned(w.seconds()/year)+unsigned(Sun(w.seconds()).season(0.))) return false;
        history.assign(pair.data()+offset,end-offset);
        return history.find(heading)==0 && history.back()=='\n';
    }

    std::string measure(bool partial) const {
        return compare(reference.world,calendar.world,initial,seasons,partial,minutes);
    }

    void report(const fs::path& directory,bool partial) const {
        auto csv=history;
        if(partial) csv+=measure(true);
        if(!storage::replaceFile(directory/csvName,std::vector<char>(csv.begin(),csv.end())))
            throw std::runtime_error("Ошибка записи drift.csv. Закройте файл и продолжите с --resume");
        std::cout<<"tick="<<calendar.world.ticks<<" seasons="<<seasons<<'/'<<4*years
                 <<" reference_min="<<minutes<<" drift.csv"<<std::endl;
    }

    int run(const Options& options) {
        if(options.resume) {
            if(!restore(options.directory)) throw std::runtime_error("Контрольная точка отсутствует или повреждена");
            if(options.minutes && minutes!=options.minutes)
                throw std::runtime_error("Нельзя менять шаг эталона внутри опыта");
            if(options.years && options.years<years) throw std::runtime_error("Нельзя уменьшить срок опыта");
        }
        if(options.years) years=options.years;
        if(options.minutes) minutes=options.minutes;
        auto& control=reference.world;
        auto& test=calendar.world;
        uint64_t goal=test.nextSeasonTick();
        using Clock=std::chrono::steady_clock;
        auto saved=Clock::now();
        if(seasons==4*years) report(options.directory,false);
        for(unsigned n=1;seasons<4*years;++n) {
            // Preserve the real Y endpoint even on the last chunk of a run.
            const auto advanced=test.integratePart(goal-test.ticks,true);
            if(!advanced || test.ticks>goal || test.ticks!=control.ticks+advanced)
                throw std::runtime_error("Ошибка календарного шага");
            while(control.ticks<test.ticks)
                control.integrate(std::min<uint64_t>(minutes*10,test.ticks-control.ticks));
            const bool boundary=test.ticks==goal;
            if(boundary) {
                ++seasons;
                history+=measure(false);
                goal=test.nextSeasonTick();
            }
            // Wall time controls only the publication of a completed pair.
            if(boundary || n%256==0 || n==options.chunks || (!options.resume && n==1) ||
               Clock::now()-saved>=std::chrono::minutes(5)) {
                checkpoint(options.directory);
                report(options.directory,!boundary);
                saved=Clock::now();
            }
            if(n==options.chunks) break;
        }
        if(seasons<4*years) { std::cout<<"PARTIAL\n"; return 0; }
        const bool ok=history.find(",FAIL\n")==std::string::npos;
        std::cout<<(ok ? "PASS\n" : "FAIL\n");
        return ok ? 0 : 3;
    }
};
} // namespace mars::longterm

int main(int argc,char** argv) {
    try {
        const mars::longterm::Options options(argc,argv);
        options.checkDirectory();
        if(!mars::loadPlanet()) throw std::runtime_error("Не удалось загрузить данные планеты");
        return mars::longterm::Experiment{}.run(options);
    } catch(const std::exception& e) {
        std::cerr<<e.what()<<'\n';
        return 2;
    }
}
