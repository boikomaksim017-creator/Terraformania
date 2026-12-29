#pragma once
#include "world.hpp"
#include "co2_d3d.hpp"
#include "d3d.hpp"
#include <future>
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
    report<<"\n### Обмен CO₂ · "<<(warp ? "WARP, программная проверка" : "аппаратный DirectCompute")
          <<"\n\n"<<name<<" · логических процессоров "<<std::thread::hardware_concurrency()
          <<" · "<<cellCount<<" ячеек · шаг 3600 с · FP64, на устройстве FP32 с проверкой на CPU.\n\n"
          <<"Буферы Direct3D со staging, байт — "<<DirectCompute::bufferBytes
          <<". Рабочая память CPU, байт — "<<sizeof(Climate::Hybrid::Scratch)<<".\n\n"
          <<"По 20 шагов после трёх разогревочных. Кадр 1920 × 1080 включает чтение изображения без вывода на экран. "
          <<"Интервал ожидания включает выполнение шейдера и обратную передачу. Время шейдера по меткам устройства входит в него.\n\n"
          <<"| Режим | Измерение | Медиана | P95 |\n|---|---|---:|---:|\n";
    Surface frame;
    Orbit view;
    for(bool draw:{false,true}) {
        World cpu,hybrid;
        cpu.speed=hybrid.speed=3;
        struct Series { std::vector<double> step,frame,upload,wait,read,compute,bytes,accepted; } series[2];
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
                if(k && batch.active) {
                    s.upload.push_back(batch.times.upload);
                    s.wait.push_back(batch.times.wait);
                    s.read.push_back(batch.times.read);
                    if(batch.times.compute>=0.) s.compute.push_back(batch.times.compute);
                    s.bytes.push_back(48.+batch.active*(sizeof(Input)+sizeof(uint32_t)));
                    s.accepted.push_back(100.*batch.accepted/batch.active);
                }
            }
            for(int n=0;n<cellCount;++n) {
                const auto& a=cpu.climate.cells[n]; const auto& b=hybrid.climate.cells[n];
                if(a.dry!=b.dry || a.gas!=b.gas || a.ground!=b.ground || a.ice!=b.ice)
                    return false;
            }
        }
        if(series[1].accepted.empty()) return false;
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
            line("Подача данных, мс",s.upload); line("Запуск и ожидание, мс",s.wait);
            line("Копирование в RAM, мс",s.read); line("Шейдер, мс",s.compute);
            line("Передано, байт",s.bytes); line("Подтверждённые интервалы, %",s.accepted);
        }
    }
    report<<"\nПроверка массы газов, льда и температуры поверхности пройдена на каждом шаге.\n";
    return bool(report);
}
} // namespace mars::co2
