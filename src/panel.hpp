#pragma once
#include "maps.hpp"
#include <cwchar>
#include <cstdarg>

namespace mars {
constexpr int panelWidth=760,panelHeight=834;
inline void drawPanel(HDC dc,const Climate& climate,Vec p,int layer,Chart chart,double time=0.) {
    const auto c=climate.local(p,time);
    const auto a=layerAt(c,layer);
    const auto b=climate.budget();
    const auto local=fields.section(p);
    const double glacier=polarSample(fields.glacier,p);
    const double initial=polarSample(atlas.polar,p);
    const double elevation=atlas.elevation(p.longitude(),p.latitude());
    const Mixture air(a.amount),total(b.gas);
    constexpr COLORREF bg=RGB(19,24,28),line=RGB(53,61,64),ink=RGB(234,233,226),
                        grey=RGB(167,181,186),warm=RGB(237,173,124),cold=RGB(130,204,204);
    auto rect=[&](int x,int y,int w,int h,COLORREF colour) {
        RECT r{x,y,x+w,y+h};
        SetDCBrushColor(dc,colour);
        FillRect(dc,&r,static_cast<HBRUSH>(GetStockObject(DC_BRUSH)));
    };
    rect(0,0,panelWidth,panelHeight,bg);
    const int sizes[]={15,16,21,14};
    HFONT fonts[4]{};
    for(int i=0;i<4;++i)
        fonts[i]=CreateFontW(-sizes[i],0,0,0,i==2?FW_SEMIBOLD:FW_NORMAL,FALSE,FALSE,FALSE,
                              DEFAULT_CHARSET,OUT_DEFAULT_PRECIS,CLIP_DEFAULT_PRECIS,ANTIALIASED_QUALITY,
                              DEFAULT_PITCH,i==1?L"Consolas":L"Segoe UI");
    auto oldFont=SelectObject(dc,fonts[0]);
    SetBkMode(dc,TRANSPARENT);
    auto text=[&](int x,int y,int style,COLORREF colour,bool right,const wchar_t* format,...) {
        wchar_t value[256]{};
        va_list args;
        va_start(args,format);
        vswprintf(value,256,format,args);
        va_end(args);
        SetTextAlign(dc,TA_TOP|(right?TA_RIGHT:TA_LEFT));
        SetTextColor(dc,colour);
        SelectObject(dc,fonts[style]);
        TextOutW(dc,x,y,value,int(wcslen(value)));
    };
    text(24,16,2,ink,false,L"Атмосфера и поверхность");
    text(736,19,1,warm,true,L"%.2f°%ls   %.2f°E",fabs(p.latitude()/deg),p.z<0?L"S":L"N",p.longitude()/deg);
    if(layer==layerCount-1)
        text(24,50,0,cold,false,L"Слой %d / 8     выше %.1f км над грунтом",layer+1,a.base*.001);
    else if(a.top<1500.)
        text(24,50,0,cold,false,L"Слой %d / 8     %.0f–%.0f м над грунтом",layer+1,a.base,a.top);
    else
        text(24,50,0,cold,false,L"Слой %d / 8     %.2f–%.2f км над грунтом",layer+1,a.base*.001,a.top*.001);
    text(736,50,3,grey,true,L"PgUp / PgDn   высота      ·      I   закрыть");
    rect(24,80,712,1,line);
    text(24,94,0,grey,false,L"Газ");
    text(167,94,0,grey,true,L"Доля, %%");
    text(270,94,0,grey,true,L"Давл., Па");
    text(390,94,0,grey,true,L"Слой, кг/м²");
    for(int i=0;i<gasCount;++i) {
        const int y=125+i*26;
        const COLORREF colour=i==CO2?warm:i==Vapour?cold:(a.amount[i]==0?grey:ink);
        text(24,y,0,colour,false,L"%ls",gases[i].name);
        text(167,y,1,colour,true,L"%.5f",100.*air.fraction(a.amount[i],Gas(i)));
        text(270,y,1,colour,true,L"%.5g",a.partial[i]);
        text(390,y,1,colour,true,L"%.4g",a.amount[i]);
    }
    rect(409,97,1,308,line);
    int row=0;
    auto readout=[&](const wchar_t* key,const wchar_t* unit,double val,COLORREF colour=RGB(234,233,226)) {
        const int y=97+row++*26;
        text(429,y,0,grey,false,L"%ls",key);
        text(736,y,1,colour,true,unit,val);
    };
    readout(L"Средняя по слою",L"%.1f °C",a.temperature-273.15);
    readout(L"Давление в середине",L"%.5g Па",a.pressure);
    readout(L"Плотность",L"%.4g г/м³",a.density*1000.);
    readout(L"Влажность",L"%.3g %%",a.relative,cold);
    readout(L"Водяной пар",L"%.4g мг/м³",a.absolute,cold);
    readout(L"Точка инея",L"%.1f °C",a.condensation-273.15);
    readout(L"Температура грунта",L"%.1f °C",c.ground-273.15);
    readout(L"Вода в грунте",L"%.4g кг/м²",c.bound);
    readout(L"Водяной лёд",L"%.4g м",local.water,cold);
    readout(L"Сухой лёд",L"%.4g м",local.dry,warm);
    readout(L"Альбедо",L"%.1f %%",100*c.albedo());
    readout(L"Высота MOLA",L"%.0f м",elevation);
    rect(24,419,712,1,line);
    text(24,435,0,ink,false,L"Вся планета");
    text(736,436,1,grey,true,L"%.1f Па    %.4g кг воздуха    %.4g кг пара",b.meanPressure(),total.mass,b.gas[Vapour]);
    text(24,471,0,grey,false,L"Шапки · от 45°");
    text(350,471,0,grey,true,L"Площадь, км²");
    text(537,471,0,grey,true,L"Лёд H₂O, кг");
    text(736,471,0,grey,true,L"Лёд CO₂, кг");
    for(int i=0;i<2;++i) {
        int y=498+24*i;
        text(24,y,0,ink,false,i?L"Южная":L"Северная");
        text(350,y,1,ink,true,L"%.0f",b.area[i]*1.e-6);
        text(537,y,1,cold,true,L"%.5g",b.waterCap[i]);
        text(736,y,1,warm,true,L"%.5g",b.cap[i]);
    }
    rect(24,556,712,1,line);
    if(chart!=Chart::natural) {
        text(24,574,0,ink,false,L"%ls",legends[int(chart)]);
        // Values in both ice maps are log(1 + thickness / reference).
        static const wchar_t* labels[][5]={
            {}, {L"−140", L"−100", L"−60", L"−20", L"+20"},
            {L"0",L"300",L"600",L"900",L"1 200"},
            {L"0",L"25",L"50",L"75",L"100"},
            {L"0",L"0,1",L"0,2",L"0,3",L"0,4"},
            {L"0",L"1 мм",L"10 м",L"1 км",L"4 км"},
            {L"0",L"6 мм",L"5 см",L"40 см",L"3 м"}
        };
        static_assert(sizeof labels/sizeof *labels==int(Chart::dry)+1);
        for(int x=0;x<=420;++x) {
            Pixel v=legendColour(x/420.);
            rect(290+x,568,1,9,RGB(v>>16,(v>>8)&255,v&255));
        }
        for(int i=0;i<5;++i) {
            double at=i*.25;
            if(chart==Chart::dry) {
                const double mm[]={0.,6.,50.,400.,3000.};
                at=log1p(mm[i])/log(3001.);
            } else if(chart==Chart::water) {
                const double metres[]={0.,.001,10.,1000.,4000.};
                at=iceScale(metres[i]);
            }
            int x=290+int(round(420.*at));
            rect(x,577,1,4,grey);
            SIZE size{};
            auto label=labels[int(chart)][i];
            SelectObject(dc,fonts[3]);
            GetTextExtentPoint32W(dc,label,int(wcslen(label)),&size);
            text(x-size.cx/2,582,3,ink,false,L"%ls",label);
        }
    } else {
        const Sun sun(time);
        const Sky sky(sun);
        double angle[2]{};
        for(int i=0;i<2;++i)
            angle[i]=asin(clamp(p.dot(unit(sky.centre[i]+p*(-radius))),-1.,1.))/deg;
        text(24,561,3,cold,false,L"Над горизонтом    Фобос %+.1f°    Деймос %+.1f°",angle[0],angle[1]);
        text(736,561,3,ink,true,L"Солнце закрыто на %.1f %%",100.*(1.-sky.transmission(p)));
        text(24,583,3,grey,false,L"Ветер ×%.2f    Утечка %.3f кг/с    Потеряно %.1f кг",
             windFactor(sun),escapeRate(sun),climate.history.escaped);
        text(736,583,3,warm,true,L"Падения  %llu    ·    J   к кратеру",
             (unsigned long long)(climate.history.impacts-climate.history.start));
    }
    rect(24,609,712,1,line);
    if(glacier>.01 || initial>0.) {
        const auto m=climate.sheet.motion(p,climate.cells);
        const wchar_t* source=initial<=0 ? L"Модель" : p.z>=0 ? L"SHARAD" :
                              p.latitude()<-86.5*deg ? L"Интерполяция у полюса" : L"MARSIS";
        text(24,620,0,cold,false,L"Ледник · %ls",source);
        text(736,620,1,ink,true,L"Толщина ≈ %.0f м    Ложе ≈ %.0f м",glacier,elevation-initial);
        if(m.mmPerYear>0)
            text(24,646,0,ink,false,L"Расчётное течение    %.3g мм за марсианский год     ·     Азимут %.0f°",m.mmPerYear,m.bearing);
        else text(24,646,0,ink,false,L"В этой ячейке расчётная скорость течения равна нулю.");
        text(24,672,3,grey,false,L"В основе толщины лежит оцифрованная карта отложений. Пылевые прослойки смоделированы.");
    } else {
        const double ti=atlas.thermalInertia(p.longitude(),p.latitude());
        const auto& cell=grid()[cellIndex(p.longitude(),p.latitude())];
        const double inertia=ti>0. ? ti : cell.inertia;
        const auto radiation=ir::transfer(c,Mixture(c.gas));
        text(24,618,0,ink,false,L"Тепловая инерция  ·  %ls",ti>0. ? L"TES" : L"оценка");
        text(736,618,1,cold,true,L"%.0f Дж/(м²·К·√с)",inertia);
        text(24,645,0,grey,false,L"ИК от атмосферы");
        text(325,645,1,warm,true,L"%.1f Вт/м²",radiation.down);
        text(376,645,0,grey,false,L"ИК в космос");
        text(736,645,1,ink,true,L"%.1f Вт/м²",radiation.space);
        text(24,672,3,grey,false,L"Расчёт точки по высоте MOLA. На картах показаны средние условия ячейки 3° × 3°.");
    }
    rect(24,699,712,1,line);
    text(24,711,0,grey,false,L"Оценка за текущий сол");
    text(433,711,1,warm,true,L"Грунт  %.1f … %.1f °C",c.minGround-273.15,c.maxGround-273.15);
    text(736,711,1,cold,true,L"Воздух у земли  %.1f … %.1f °C",c.minAir-273.15,c.maxAir-273.15);
    rect(24,743,712,1,line);
    text(24,751,3,grey,false,L"Высота середины слоя по массе");
    text(736,751,3,grey,true,L"Средняя температура воздуха, °C");
    for(int j=0;j<layerCount;++j) {
        const auto z=layerAt(c,j);
        const int x=24+j*89;
        if(j==layer) {
            rect(x,775,87,49,RGB(28,53,56));
            rect(x,775,87,2,cold);
        } else if(j && j!=layer+1) rect(x-1,780,1,39,line);
        auto centreText=[&](int y,int font,COLORREF colour,const wchar_t* format,double value) {
            wchar_t label[32]{};
            swprintf_s(label,format,value);
            SIZE extent{};
            SelectObject(dc,fonts[font]);
            GetTextExtentPoint32W(dc,label,int(wcslen(label)),&extent);
            text(x+(87-extent.cx)/2,y,font,colour,false,L"%ls",label);
        };
        if(z.centre<1000.) centreText(779,3,j==layer?cold:grey,L"%.0f м",z.centre);
        else centreText(779,3,j==layer?cold:grey,L"%.1f км",.001*z.centre);
        centreText(801,1,j==layer?cold:ink,L"%+.1f",z.temperature-273.15);
    }
    SelectObject(dc,oldFont);
    for(auto font:fonts) DeleteObject(font);
}
} // namespace mars
