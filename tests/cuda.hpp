#pragma once
#include "co2.hpp"
#include "cuda_driver.hpp"
#include "spectral.hpp"

namespace mars::testco2 {
inline void checkCuda() {
    spectralCases();
    using DeviceUnderTest=cuda::Pipeline<cuda::HostDriver>;
    using cuda::Kernel;
    World initial;
    World cpu=initial;
    cpu.integrate(600);
    {
        DeviceUnderTest device;
        device.driver.noMemory=true;
        Climate::Hybrid job(device,device.init());
        assert(job.status==Status::memory && !job.work);
        World actual=initial;
        actual.integrate(600,false,&job);
        same(cpu,actual);
    }
    for(auto stage:{Kernel::down,Kernel::thermal,Kernel::columns,Kernel::horizontal,Kernel::equilibrium}) {
        DeviceUnderTest device;
        device.driver.fail=stage;
        Climate::Hybrid job(device,device.init());
        World actual=initial;
        actual.integrate(600,false,&job);
        assert(job.status==Status::device && !job.work);
        if(stage==Kernel::horizontal || stage==Kernel::equilibrium) compareColumns(cpu,actual,true);
        else same(cpu,actual);
    }
    DeviceUnderTest device;
    Climate::Hybrid job(device,device.init());
    assert(job.work && job.limit==cellCount);
    {
        World local=initial;
        device.driver.reject=true;
        local.integrate(600,false,&job);
        assert(job.status==Status::ready && !job.accepted);
        compareColumns(cpu,local,true);
        device.driver.reject=false;
    }
    Save accelerated;
    accelerated.world.integrate(600,false,&job);
    compareColumns(cpu,accelerated.world,true);
    assert(job.accepted>cellCount/2 && job.times.passes==5 && job.times.compute<0.);
    assert(job.times.bytes==cellCount*(sizeof(spectral::Input)+sizeof(thermalgpu::Input)+
        sizeof(cuda::Compact)+sizeof(horizontal::Input)+layerCount*sizeof(double)));
    assert(job.times.download==cellCount*(sizeof(down::Result)+sizeof(thermalgpu::Result)+
        sizeof(co2::Result)+sizeof(horizontal::Result)+layerCount*sizeof(double)));
    assert(job.times.skipped==cellCount*(sizeof(co2::Input)-sizeof(cuda::Compact)+sizeof(spectral::Trace)));
    {
        auto rich=initial.climate.cells[cellCount/2];
        rich.layers[0].gas[H2]=1.e-3;
        rich.layers[3].gas[SO2]=2.e-4;
        rich.collectAir();
        spectral::Input in;
        spectral::Trace trace;
        assert(spectral::pack(rich,3600.,in,trace));
        co2::Times t;
        down::Result out;
        assert(device.beginSpectral(&in,&trace,&out,1,t)==Status::ready);
        assert(device.endDown(t)==Status::ready && t.bytes==sizeof(in)+sizeof(trace));
        ir::Radiation reference(rich,Mixture(rich.gas)),computed;
        reference.downward(rich,3600.);
        assert(down::accept(rich,3600.,out,computed) && fabs(reference.down-computed.down)<.001);
    }
    // Round-trip a partially accumulated short step in each direction.
    accelerated.world.integrate(7,false,&job);
    Save continued;
    std::vector<char> image;
    assert(storage::encode(accelerated,image) && storage::decode(image,continued));
    same(accelerated.world,continued.world);
    continued.world.integrate(11);
    image.clear();
    assert(storage::encode(continued,image) && storage::decode(image,accelerated));
    for(unsigned ticks:{1u,20u,60u,600u}) {
        continued.world.integrate(ticks);
        accelerated.world.integrate(ticks,false,&job);
        compareColumns(continued.world,accelerated.world);
        assert(job.status==Status::ready);
    }
    std::puts("CUDA kernels on host: resident IR, soil/ice/rocks, circulation, equilibrium, saves and fault recovery passed");
}
} // namespace mars::testco2
