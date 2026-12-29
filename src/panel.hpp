#pragma once
#include "maps.hpp"
#include <cwchar>
#include <cstdarg>

namespace mars {
constexpr int panelWidth=760,panelHeight=634;
inline const wchar_t* heightsText[]={L"0–10 м",L"10–100 м",L"100 м – 1 км",L"1–5 км",
    L"5–15 км",L"15–50 км",L"50–100 км",L"выше 100 км"};

inline void drawPanel(HDC dc,const Climate& climate,Vec p,int layer,Chart chart) {
    const auto& c=climate.at(p);
    const auto a=layerAt(c,layer);
    const auto b=climate.budget();
    const Mixture air(c.gas),total(b.gas);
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
    text(24,16,2,ink,false,L"Атмосфера Марса");
    text(736,19,1,warm,true,L"%.2f°%ls   %.2f°E",fabs(p.latitude()/deg),p.z<0?L"S":L"N",p.longitude()/deg);
    text(24,50,0,cold,false,L"Слой %d / 8     %ls",layer+1,heightsText[layer]);
    text(736,50,3,grey,true,L"PgUp / PgDn   высота      ·      I   закрыть");
    rect(24,80,712,1,line);
    text(24,94,0,grey,false,L"Газ");
    text(167,94,0,grey,true,L"Объём, %");
    text(270,94,0,grey,true,L"Давл., Па");
    text(390,94,0,grey,true,L"Слой, кг/м²");
    for(int i=0;i<gasCount;++i) {
        const int y=125+i*26;
        const COLORREF colour=i==CO2?warm:i==Vapour?cold:(c.gas[i]==0?grey:ink);
        text(24,y,0,colour,false,L"%ls",gases[i].name);
        text(167,y,1,colour,true,L"%.5f",100.*air.fraction(c.gas[i],Gas(i)));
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
    readout(L"Температура воздуха",L"%.1f °C",a.temperature-273.15);
    readout(L"Давление",L"%.5g Па",a.pressure);
    readout(L"Плотность",L"%.4g г/м³",a.density*1000.);
    readout(L"Влажность",L"%.3g %%",a.relative,cold);
    readout(L"Водяной пар",L"%.4g мг/м³",a.absolute,cold);
    readout(L"Точка инея",L"%.1f °C",a.condensation-273.15);
    readout(L"Поверхность",L"%.1f °C",c.ground-273.15);
    readout(L"Вода в грунте",L"%.4g кг/м²",c.bound);
    readout(L"Водяной лёд",L"%.4g м",c.ice/densityIce,cold);
    readout(L"Сухой лёд",L"%.4g м",c.dry/densityCO2,warm);
    readout(L"Альбедо",L"%.1f %%",100*c.albedo());
    readout(L"Высота MOLA",L"%.0f м",atlas.elevation(p.longitude(),p.latitude()));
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
        text(24,572,0,ink,false,L"%ls",legends[int(chart)]);
        for(int x=0;x<320;++x) {
            Pixel v=legendColour(x/319.);
            rect(416+x,574,1,12,RGB(v>>16,(v>>8)&255,v&255));
        }
    } else text(24,572,0,grey,false,L"F4   воздух     F6   давление     F7   влажность     F8   грунт     F10   лёд H₂O     F11   лёд CO₂");
    text(24,600,3,grey,false,L"Верхние слои рассчитаны по столбу газа. Площадь шапок учитывает от 1 кг/м² каждого льда.");
    SelectObject(dc,oldFont);
    for(auto font:fonts) DeleteObject(font);
}
} // namespace mars
