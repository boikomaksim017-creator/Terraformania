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
    report<<"\n### CO₂, вода, ИК-излучение газа и облаков, теплообмен · "<<(warp ? "WARP, программная проверка" : "аппаратный DirectCompute")
          <<"\n\n"<<name<<" · логических процессоров "<<std::thread::hardware_concurrency()
          <<" · "<<cellCount<<" ячеек · шаг 3600 с · FP64, на устройстве FP32 с проверкой на CPU.\n\n"
          <<"Буферы Direct3D со staging, байт — "<<DirectCompute::bufferBytes
          <<". Рабочая память CPU, байт — "<<sizeof(Climate::Hybrid::Scratch)
          <<". Однократная загрузка спектров, байт — "<<spectralEntries*sizeof(float)<<".\n\n"
          <<"По 20 шагов после трёх разогревочных. Кадр 1920 × 1080 включает чтение изображения без вывода на экран. "
          <<"Интервал ожидания включает выполнение шейдера и обратную передачу. Время шейдера по меткам устройства входит в него.\n\n"
          <<"| Режим | Измерение | Медиана | P95 |\n|---|---|---:|---:|\n";
    Surface frame;
    Orbit view;
    double maxGround=0.,maxAir=0.,maxDry=0.,maxIce=0.,maxGas=0.,maxCloud=0.,maxDrops=0.;
    for(bool draw:{false,true}) {
        World cpu,hybrid;
        cpu.speed=hybrid.speed=3;
        struct Series { std::vector<double> step,frame,upload,wait,read,compute,bytes,accepted,cloudy; } series[2];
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
                    s.bytes.push_back(double(sizeof(Constants)+batch.active*(sizeof(Input)+sizeof(Result))));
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
                    if(!track(maxAir,a.layers[l].temperature-b.layers[l].temperature) ||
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
            line("Подача данных, мс",s.upload); line("Запуск и ожидание, мс",s.wait);
            line("Копирование в RAM, мс",s.read); line("Шейдер, мс",s.compute);
            line("Передано, байт",s.bytes); line("Принятые колонки, %",s.accepted);
            line("Слоёв с облаками в пакете",s.cloudy);
        }
    }
    const bool match=maxGround<.001 && maxAir<.002 && maxDry<1.e-5 && maxIce<1.e-6 && maxGas<1.e-5 &&
                     maxCloud<1.e-6 && maxDrops<1.e-6;
    report<<"\nМаксимумы расхождений с CPU за все шаги. Поверхность "<<maxGround
          <<" К, воздух "<<maxAir<<" К, сухой лёд "<<maxDry<<" кг/м², водяной иней и связанная вода "
          <<maxIce<<" кг/м², газы "<<maxGas<<" кг/м², облачный конденсат "<<maxCloud
          <<" кг/м², капли "<<maxDrops<<" кг/м². "
          <<(match ? "Проверка пройдена." : "Допуск превышен.")<<"\n";
    return match && bool(report);
}
} // namespace mars::co2
