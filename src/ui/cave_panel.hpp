#pragma once
#include "../view/maps.hpp"

namespace mars::cave {
// Longitudinal section, independent of the bearing of the main camera.
// Draw the same diagnostic overlay for the CPU and Direct3D backends.
template<class Rect,class Text>
inline void dashboard(const Climate& climate,int id,int active,double time,Rect rect,Text text) {
    constexpr COLORREF ink=RGB(238,236,227),grey=RGB(167,181,186),cold=RGB(130,211,213),
        warm=RGB(242,176,112),line=RGB(55,64,69),dark=RGB(16,21,26);
    const auto& state=climate.caves[id];
    const auto& geom=caverns()[id];
    const auto& plan=plans()[id];
    const auto& place=geom.site;
    const auto& z=state.zone[active];
    const auto& g=plan.room[active];
    const Mixture mixture(z.air.gas);
    const int minutes=int(60.*Sun(time).hour(place.longitude()))%1440;
    constexpr const wchar_t* names[]={L"Галерея А",L"Входной зал",L"Галерея Б"};
    text(24,14,2,ink,false,L"Пещера №%d   ·   Микроклимат",id+1);
    text(736,18,1,warm,true,L"%02d:%02d    %.2f°%ls  %.2f°E",minutes/60,minutes%60,
         fabs(place.latitude()/deg),place.z<0?L"S":L"N",place.longitude()/deg);
    text(24,49,3,cold,false,L"PgUp / PgDn   камера     C   следующая пещера     V   закрыть");
    text(736,49,3,grey,true,L"Продольный разрез · оси растянуты");
    rect(24,76,712,1,line);
    text(24,88,0,grey,false,L"Снаружи");
    text(110,88,1,ink,false,L"%.1f Па   %+.1f °C",state.outside,state.outsideT-273.15);
    text(736,88,1,grey,true,L"Ветер ≈ %.2g м/с    Вход Ø %.1f м",state.wind,2.*geom.mouth);
    double lo=z.air.t,hi=lo;
    for(int j=0;j<rooms;++j) {
        const auto& room=state.zone[j];
        lo=std::min(lo,room.air.t); hi=std::max(hi,room.air.t);
        for(int f=0;f<faces;++f) {
            const double t=room.average(plan.room[j],f).t;
            lo=std::min(lo,t); hi=std::max(hi,t);
        }
    }
    const double tick=std::max(.5,ceil(hi-lo)/2.);
    const double left=floor((lo-273.15)/tick)*tick;
    auto colour=[&](double value) {
        constexpr Pixel colors[]={0x537cca,0x68c6cf,0xf5c583,0xe86942};
        const double f=3.*saturate(value);
        const int i=std::min(2,int(f));
        const auto v=mix(colors[i],colors[i+1],f-i);
        return RGB(v>>16,(v>>8)&255,v&255);
    };
    auto temp=[&](double t) { return colour((t-273.15-left)/(3.*tick)); };
    rect(24,121,712,176,RGB(34,40,44));
    for(int x=0;x<712;++x) {
        const double a=(x+.5)/356.-1.;
        const auto cut=geom.sectionAB(a,0.);
        const auto& r=state.zone[geom.room(a)];
        const int upper=121+int(149.*cut.roof/geom.depth),lower=121+int(149.*cut.floor/geom.depth);
        if(upper>121) rect(24+x,upper-4,1,5,temp(r.skin[Ceiling].t));
        rect(24+x,upper,1,lower-upper,temp(r.air.t));
        rect(24+x,lower,1,5,temp(r.skin[Floor].t));
        if(fabs(a)>.987) rect(24+x,upper,1,lower-upper,temp(r.average(plan.room[geom.room(a)],Wall).t));
    }
    // Arrows give the sign of the net transfer. A paired exchange can
    // persist with zero net transfer, reported separately below.
    auto arrow=[&](int x,int y,bool vertical,double signedFlow) {
        const int dir=signedFlow>0.?1:-1;
        if(!signedFlow) return;
        auto mark=[&](int u,int v,int w,int h,COLORREF shade) {
            if(vertical) rect(x+v,y+u,h,w,shade); else rect(x+u,y+v,w,h,shade);
        };
        mark(-19,-8,39,17,dark);
        mark(-13,-1,27,3,ink);
        for(int i=0;i<6;++i) mark(dir*(14-i),-i,1,1+2*i,ink);
    };
    arrow(380,140,true,state.entry.net);
    for(int side=0;side<2;++side) {
        const int dir=side?1:-1,x=380+dir*int(round(356.*geom.neck(side)));
        const auto v=geom.sectionAB(dir*geom.neck(side),0.);
        arrow(x,121+int(74.5*(v.roof+v.floor)/geom.depth),false,dir*state.duct[side].net);
    }
    text(34,127,3,ink,false,L"Свод");
    text(726,270,3,ink,true,L"Дно");
    for(int x=0;x<190;++x) rect(224+x,309,1,8,colour(x/189.));
    text(24,304,0,grey,false,L"Температура");
    text(215,304,1,ink,true,L"%+.1f",left);
    text(425,304,1,ink,false,L"%+.1f °C",left+3.*tick);
    text(736,304,3,grey,true,L"Стрелки · поток газа, кг/с");
    for(int j=0;j<rooms;++j) {
        const int x=24+j*240;
        const auto& r=state.zone[j];
        rect(x,336,232,88,j==active?RGB(31,55,59):RGB(29,35,39));
        rect(x,336,232,3,j==active?cold:line);
        text(x+10,345,0,j==active?cold:ink,false,L"%ls",names[j]);
        text(x+222,345,1,ink,true,L"%+.1f °C",r.air.t-273.15);
        text(x+10,369,1,ink,false,L"%.1f Па",r.pressure(plan.room[j]));
        text(x+222,369,1,ink,true,L"Влажн. %.3g %%",100.*r.humidity(plan.room[j]));
        const auto f=j==1?state.entry:state.duct[j/2];
        text(x+10,394,3,grey,false,j==1?L"От входа":L"Из зала");
        text(x+222,394,1,f.net>=0.?warm:cold,true,L"%+.3g",f.net);
    }
    text(24,435,2,ink,false,L"%ls",names[active]);
    text(736,441,1,cold,true,L"%.6g м³   ·   %.4g кг/м³   ·   %.5g кг газа",z.space(g),mixture.mass/z.space(g),mixture.mass);
    rect(24,473,712,1,line);
    constexpr const wchar_t* faceName[]={L"Дно",L"Стены",L"Свод"};
    text(24,483,3,grey,false,L"Порода");
    text(201,483,3,grey,true,L"У газа, °C");
    text(300,483,3,cold,true,L"10 см, °C");
    text(399,483,3,cold,true,L"20 см, °C");
    text(506,483,3,grey,true,L"Площадь, м²");
    text(612,483,3,grey,true,L"Иней, г/м²");
    text(736,483,3,grey,true,L"Свет, Вт/м²");
    for(int f=0;f<faces;++f) {
        const auto skin=z.average(g,f);
        const double area=g.part[f].area;
        const int y=507+25*f;
        rect(24,y+4,10,10,temp(skin.t));
        text(45,y,0,ink,false,L"%ls",faceName[f]);
        text(201,y,1,ink,true,L"%+.2f",skin.t-273.15);
        text(300,y,1,cold,true,L"%+.2f",skin.middle-273.15);
        text(399,y,1,cold,true,L"%+.2f",skin.inner-273.15);
        text(506,y,1,ink,true,L"%.6g",area);
        text(612,y,1,ink,true,L"%.4g",1000.*skin.ice/area);
        text(736,y,1,warm,true,L"%.4g",state.light[active*faces+f]/area);
    }
    rect(24,588,712,1,line);
    text(24,599,0,ink,false,L"Состав газа   ·   мольные доли, %%");
    text(525,599,1,cold,true,L"Вода %.4g кг",z.liquid());
    text(736,599,1,cold,true,L"Пар %.4g г/м³",1000.*z.air.gas[Vapour]/z.space(g));
    for(int i=0;i<gasCount;++i) {
        const int x=24+i%4*181,y=628+i/4*24;
        text(x,y,0,grey,false,L"%ls",gases[i].name);
        text(x+156,y,1,ink,true,L"%.5g",100.*mixture.fraction(z.air.gas[i],Gas(i)));
    }
    rect(24,708,712,1,line);
    const Flow flow=active==1 ? state.entry : state.duct[active/2];
    text(24,720,0,grey,false,L"Встречный обмен по проходу");
    text(736,720,1,ink,true,L"%.4g кг/с в каждую сторону",flow.both);
    if(active==1) {
        text(24,748,0,grey,false,L"Обмен через вход · площадь проёма");
        text(736,748,1,ink,true,L"%.5g м²",plan.mouth);
    } else {
        text(24,748,0,grey,false,L"Сечение прохода   %.4g м²",plan.passage[active/2].area);
        text(736,748,1,ink,true,L"Трещины  %+.3g кг/с",state.leak[active/2].net);
    }
    text(24,778,3,grey,false,L"Плюс означает приток. Давление снаружи учитывает высоту MOLA. Воздух у входа — оценка ячейки.");
    text(24,802,3,grey,false,L"Глубина 10 и 20 см отсчитана от границы с газом вглубь породы. Потоки даны за последний шаг.");
}
} // namespace mars::cave
