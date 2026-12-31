#pragma once
#include "../sim/core/world.hpp"
#include "../compute/d3d11/co2_d3d.hpp"
#include "../render/d3d.hpp"
#include <future>
#include <thread>
#include <ostream>

namespace mars::co2 {
// Identical initial worlds, MSVC parallel column loop, timed AFTER warm-up.
// A second pair measures a 1080p offscreen frame concurrently with physics.
// The frame reads the previous snapshot, never the world being advanced.
inline bool benchmark(std::ostream& report,bool warp) {
    using Clock=std::chrono::steady_clock;
    auto elapsed=[](Clock::time_point t) {
        return std::chrono::duration<double,std::milli>(Clock::now()-t).count();
    };
    DirectCompute gpu;
    const auto status=gpu.init(warp);
    if(status!=Status::ready) {
        report<<"DirectCompute недоступен. Код состояния "<<int(status)<<".\n";
        return false;
    }
    Climate::Hybrid batch(gpu);
    DirectRenderer renderer;
    if(!batch.work || !renderer.init(nullptr,warp ? D3D_DRIVER_TYPE_WARP : D3D_DRIVER_TYPE_HARDWARE))
        return false;
    char name[512]{};
    WideCharToMultiByte(CP_UTF8,0,gpu.adapter,-1,name,sizeof(name),nullptr,nullptr);
    report<<"\n### Колонки атмосферы, ИК-излучение и ветер · "<<(warp ? "WARP, программная проверка" : "аппаратный DirectCompute")
          <<"\n\n"<<name<<" · логических процессоров "<<std::thread::hardware_concurrency()
          <<" · "<<cellCount<<" ячеек · шаг 3600 с · FP64. Прогноз FP32 с проверкой на CPU. Дополнительные этапы FP64 на устройстве при наличии поддержки.\n\n"
          <<"Буферы Direct3D со staging, байт — "<<DirectCompute::bufferBytes
          <<". Рабочая память CPU, байт — "<<sizeof(Climate::Hybrid::Scratch)
          <<". Однократная загрузка спектров, байт — "<<spectralEntries*sizeof(float)<<".\n\n"
          <<"Поддержка FP64 на устройстве — "<<(gpu.supportsWind() ? "да" : "нет")
          <<". При включении ИК и ветра дополнительно резервируются буферы Direct3D, байт — "
          <<DirectCompute::opticalBufferBytes<<" и "<<DirectCompute::windBufferBytes
          <<", включая таблицу ИК "<<DirectCompute::opticalTableBytes
          <<". Дополнительная память CPU, байт — "<<sizeof(Climate::Hybrid::OpticalScratch)
          <<" и "<<sizeof(wind::Batch::Scratch)<<".\n\n"
          <<"По 20 шагов после трёх разогревочных. Кадр 1920 × 1080 включает чтение изображения без вывода на экран. "
          <<"Интервал ожидания включает выполнение шейдера и обратную передачу. Время шейдера по меткам устройства входит в него.\n\n"
          <<"| Режим | Измерение | Медиана | P95 |\n|---|---|---:|---:|\n";
    Surface frame;
    Orbit view;
    double maxGround=0.,maxAir=0.,maxDry=0.,maxIce=0.,maxGas=0.,maxCloud=0.,maxDrops=0.,maxWind=0.;
    for(bool draw:{false,true}) {
        World cpu,hybrid;
        cpu.speed=hybrid.speed=3;
        struct DeviceSeries {
            std::vector<double> upload,wait,read,compute;
            void add(const Times& t) {
                upload.push_back(t.upload);
                wait.push_back(t.wait);
                read.push_back(t.read);
                if(t.compute>=0.) compute.push_back(t.compute);
            }
        };
        struct Series {
            std::vector<double> step,frame,bytes,accepted,cloudy,light,columns,windMs,escape,ice,history;
            DeviceSeries prediction,optics,winds;
        } series[2];
        for(int i=-3;i<20;++i) {
            for(int j=0;j<2;++j) {
                const int k=(i%2==0) ? j : 1-j;
                auto& w=k ? hybrid : cpu;
                auto& s=series[k];
                const double time=w.seconds();
                auto run=[&]{
                    const auto t=Clock::now();
                    w.advance(k ? &batch : nullptr);
                    return elapsed(t);
                };
                double stepMs=0.,frameMs=0.;
                if(draw) {
                    fields.update(w.climate,Chart::natural);
                    auto task=std::async(std::launch::async,run);
                    const auto t=Clock::now();
                    const bool ok=renderer.globe(1920,1080,view,time) && renderer.readback(frame);
                    frameMs=elapsed(t);
                    stepMs=task.get();
                    if(!ok) return false;
                } else stepMs=run();
                if(batch.status!=Status::ready) return false;
                if(i<0) continue;
                s.step.push_back(stepMs);
                if(draw) s.frame.push_back(frameMs);
                const auto& timing=w.timing;
                s.light.push_back(timing.light);
                s.columns.push_back(timing.columns);
                s.windMs.push_back(timing.wind);
                s.escape.push_back(timing.escape);
                s.ice.push_back(timing.ice);
                s.history.push_back(timing.history);
                if(k && batch.active) {
                    s.prediction.add(batch.times);
                    if(batch.opticalCount) s.optics.add(batch.opticalTimes);
                    if(batch.winds.completed) s.winds.add(batch.winds.times);
                    s.bytes.push_back(double(sizeof(Constants)+batch.active*(sizeof(Input)+sizeof(Result))
                                             +batch.opticalBytes+batch.winds.bytes));
                    s.accepted.push_back(100.*batch.accepted/batch.active);
                    unsigned cloudy=0;
                    for(unsigned p=0;p<batch.active;++p) {
                        const auto& input=batch.work->input[p];
                        for(int l=0;l<layerCount;++l)
                            if(input.cloudIce[l]>0.f || input.cloudDrops[l]>0.f) ++cloudy;
                    }
                    s.cloudy.push_back(cloudy);
                }
            }
            for(int n=0;n<cellCount;++n) {
                const auto& a=cpu.climate.cells[n]; const auto& b=hybrid.climate.cells[n];
                auto track=[](double& peak,double diff) {
                    if(!std::isfinite(diff)) return false;
                    peak=fmax(peak,fabs(diff));
                    return true;
                };
                if(!track(maxGround,a.ground-b.ground) || !track(maxIce,a.ice-b.ice) ||
                   !track(maxIce,a.bound-b.bound) || !track(maxDry,a.dry-b.dry)) return false;
                for(int l=0;l<layerCount;++l)
                    if(!track(maxWind,a.wind[l].east-b.wind[l].east) ||
                       !track(maxWind,a.wind[l].north-b.wind[l].north) ||
                       !track(maxAir,a.layers[l].temperature-b.layers[l].temperature) ||
                       !track(maxCloud,a.layers[l].cloud-b.layers[l].cloud) ||
                       !track(maxDrops,a.layers[l].drops-b.layers[l].drops)) return false;
                for(int g=0;g<gasCount;++g)
                    if(!track(maxGas,a.gas[g]-b.gas[g])) return false;
            }
        }
        if(series[1].accepted.empty() || !batch.accepted) return false;
        for(int k=0;k<2;++k) {
            auto line=[&](const char* label,std::vector<double>& v) {
                if(v.empty()) return;
                std::sort(v.begin(),v.end());
                const size_t n=v.size();
                report<<"| "<<(k ? (warp ? "CPU + WARP" : "CPU + GPU") : "CPU")
                      <<(draw ? ", с кадром" : ", без кадра")<<" | "<<label<<" | "
                      <<(v[(n-1)/2]+v[n/2])*.5<<" | "<<v[(95*n+99)/100-1]<<" |\n";
            };
            auto& s=series[k];
            line("Полный шаг, мс",s.step); line("Кадр, мс",s.frame);
            line("Освещение, мс",s.light); line("Колонки, мс",s.columns);
            line("Ветер и перенос, мс",s.windMs); line("Потери в космос, мс",s.escape);
            line("Ледники, мс",s.ice); line("Учёт, мс",s.history);
            auto deviceLines=[&](const std::string& stage,DeviceSeries& d) {
                line((stage+" · подача, мс").c_str(),d.upload);
                line((stage+" · запуск и ожидание, мс").c_str(),d.wait);
                line((stage+" · чтение, мс").c_str(),d.read);
                line((stage+" · шейдер, мс").c_str(),d.compute);
            };
            deviceLines("Прогноз",s.prediction);
            deviceLines("ИК FP64",s.optics);
            deviceLines("Ветер FP64",s.winds);
            line("Передано, байт",s.bytes); line("Принятые колонки, %",s.accepted);
            line("Слоёв с облаками в пакете",s.cloudy);
        }
    }
    report<<"\nОтдельные строки ИК и ветра FP64 появляются при успешном запуске на устройстве. "
          <<"Коды состояния в конце теста (0 — работает, 1 — недоступно, 2 — память, 3 — шейдер, 4 — устройство, 5 — данные) "
          <<int(batch.opticalStatus)<<" и "<<int(batch.winds.status)<<".\n";
    const bool match=maxWind<.001 && maxGround<.001 && maxAir<.002 && maxDry<1.e-5 && maxIce<1.e-6 && maxGas<1.e-5 &&
                     maxCloud<1.e-6 && maxDrops<1.e-6;
    report<<"\nМаксимумы расхождений с CPU за все шаги. Поверхность "<<maxGround
          <<" К, воздух "<<maxAir<<" К, сухой лёд "<<maxDry<<" кг/м², водяной иней и связанная вода "
          <<maxIce<<" кг/м², газы "<<maxGas<<" кг/м², облачный конденсат "<<maxCloud
          <<" кг/м², капли "<<maxDrops<<" кг/м², компоненты ветра "<<maxWind<<" м/с. "
          <<(match ? "Проверка пройдена." : "Допуск превышен.")<<"\n";
    return match && bool(report);
}
} // namespace mars::co2
