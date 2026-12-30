#pragma once
#include "../view/maps.hpp"
#include "cave_panel.hpp"
#include "planet_panel.hpp"
#include <cwchar>
#include <cstdarg>

namespace mars {
constexpr int panelWidth=760,panelHeight=834;
inline void depthLabel(wchar_t (&value)[32],int i) {
    const double d=soil::z[i];
    if(!i) swprintf_s(value,L"0 м");
    else if(d<.01) swprintf_s(value,L"%.0f мм",1000.*d);
    else if(d<1.) swprintf_s(value,L"%.3g см",100.*d);
    else swprintf_s(value,L"%.3g м",d);
}
inline void drawPanel(HDC dc,const Climate& climate,Vec p,int layer,Chart chart,double time=0.,
                      int depth=-1,int caveId=-1,int bed=-1,int room=-1,const stats::Page* page=nullptr) {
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
    if(page) {
        stats::dashboard(climate,*page,time,rect,text);
        SelectObject(dc,oldFont);
        for(auto font:fonts) DeleteObject(font);
        return;
    }
    if(room>=0 && caveId>=0) {
        cave::dashboard(climate,caveId,room,time,rect,text);
        SelectObject(dc,oldFont);
        for(auto font:fonts) DeleteObject(font);
        return;
    }
    const bool windChart=chart==Chart::wind;
    const bool skyChart=depth<0 && bed<0 && (chart==Chart::clouds || chart==Chart::balance || windChart);
    const auto c=bed>=0 || skyChart ? climate.at(p) : climate.local(p,time);
    const auto a=layerAt(c,layer);
    const auto b=climate.budget();
    const auto local=fields.section(p);
    const double glacier=polarSample(fields.glacier,p);
    const double initial=polarSample(atlas().polar,p);
    const double elevation=atlas().elevation(p.longitude(),p.latitude());
    const Mixture air(a.amount),total(b.gas);
    if(bed>=0) {
        const auto& g=c.strata;
        const auto& selected=g.bed[bed];
        const double w=soil::width(bed);
        const auto m=c.medium(grid()[cellIndex(p.longitude(),p.latitude())].inertia);
        const int edge=std::min(bed,soil::beds-2);
        const bool running=(g.drive&(1u<<edge))!=0;
        text(24,16,2,ink,false,L"Геологический разрез");
        text(736,19,1,warm,true,L"%.2f°%ls  %.2f°E",fabs(p.latitude()/deg),p.z<0?L"S":L"N",p.longitude()/deg);
        text(24,50,0,cold,false,L"Модель по меридиану   ·   ячейки 3° × 3°");
        text(736,50,3,grey,true,L"PgUp / PgDn   пласт      K   карта льда      L   закрыть");
        rect(24,79,712,1,line);
        text(24,93,0,ink,false,L"Глубина, м");
        text(403,93,3,grey,true,L"Юг     ·     центр     ·     север");
        text(438,93,0,ink,false,L"Пласт %d из %d",bed+1,soil::beds);
        text(736,93,0,cold,true,L"Доли по массе");
        constexpr COLORREF colour[]={RGB(223,140,99),RGB(238,193,126),RGB(163,110,86),
            RGB(101,107,116),RGB(193,163,137),RGB(110,194,216),RGB(204,236,255),RGB(143,183,165),RGB(63,155,250)};
        constexpr const wchar_t* name[]={L"Пыль",L"Песок",L"Реголит",L"Базальт",L"Осадочная порода",
                                         L"Поровый лёд",L"Пластовый лёд",L"Пар в порах",L"Жидкая вода"};
        // Each strip is a real neighbouring cell. Area of each colour
        // inside a strip shows the mass fractions, on expanded depth rows.
        for(int j=0;j<soil::beds;++j) {
            const int y=134+j*30;
            const bool active=j==bed;
            if(active) rect(20,y-3,392,34,RGB(34,63,70));
            text(91,y+4,1,active?cold:grey,true,L"%.4g",soil::face(soil::first[j]));
            for(int col=-7;col<=7;++col) {
                const auto point=radial(p.longitude(),p.latitude()+col*3.*deg);
                const auto& sample=climate.at(point).strata.bed[j];
                const int x=104+(col+7)*20;
                double amount=0.;
                int top=0;
                for(int k=0;k<9;++k) {
                    amount+=k<soil::grains ? sample.kg[k] : k==5 ? sample.pore : k==6 ? sample.lens : k==7 ? sample.vapour : sample.liquid;
                    const int end=int(round(28.*amount/sample.mass()));
                    if(end>top) rect(x,y+top,20,end-top,colour[k]);
                    top=end;
                }
            }
            if(j<soil::beds-1 && (g.drive&(1u<<j))) rect(100,y+28,308,2,warm);
        }
        rect(244,129,1,367,ink); rect(263,129,1,367,ink);
        rect(241,132+30*bed,26,2,ink); rect(241,162+30*bed,26,2,ink);
        text(91,495,1,grey,true,L"500");
        text(104,495,3,grey,false,L"Границы пластов · шкала неравномерная");
        for(int k=0;k<9;++k) {
            const int y=133+k*39;
            const double mass=k<soil::grains ? selected.kg[k] : k==5 ? selected.pore :
                               k==6 ? selected.lens : k==7 ? selected.vapour : selected.liquid;
            const double share=mass/selected.mass();
            rect(439,y+5,10,10,colour[k]);
            text(459,y,0,ink,false,L"%ls",name[k]);
            text(736,y,1,ink,true,share>0. && share<.0001 ? L"<0.01 %%" : L"%.2f %%",100.*share);
            rect(439,y+25,297,4,line);
            const int pixels=int(round(297.*share));
            if(pixels) rect(439,y+25,pixels,4,colour[k]);
        }
        text(439,495,1,cold,false,L"%.4g – %.4g м",soil::face(soil::first[bed]),soil::face(soil::first[bed+1]));
        text(736,495,1,cold,true,L"%+.2f °C",c.meanBed(bed)-273.15);
        rect(24,527,712,1,line);
        auto metric=[&](int x,int y,const wchar_t* title,const wchar_t* format,double value) {
            text(x,y,3,grey,false,L"%ls",title);
            text(x,y+20,1,ink,false,format,value);
        };
        metric(24,536,L"Плотность",L"%.1f кг/м³",selected.mass()/w);
        metric(202,536,L"Теплоёмкость",L"%.1f Дж/(кг·К)",selected.capacity()/selected.mass());
        metric(397,536,L"Теплопроводность",L"%.4g Вт/(м·К)",m.conductivity[bed]);
        metric(600,536,L"Свободные поры",L"%.3g %%",100.*selected.empty(w)/w);
        metric(24,588,L"Лёд в пласте",L"%.5g кг/м²",selected.ice());
        metric(202,588,L"Пар в пласте",L"%.4g г/м²",selected.vapour*1000.);
        metric(397,588,L"Жидкая вода",L"%.4g кг/м²",selected.liquid);
        const int top=soil::first[bed];
        const double q=top ? m.k[top]*(c.node(top-1)-c.node(top)) : m.k[1]*(c.ground-c.node(1));
        metric(600,588,L"Поток (+ вниз)",L"%+.3g Вт/м²",q);
        rect(24,645,712,1,line);
        text(24,658,0,cold,false,L"Подземный лёд · до 500 м");
        text(736,658,1,ink,true,L"%.5g кг/м²    ≈ %.4g м чистого льда",g.ice(),g.ice()/densityIce);
        text(24,687,3,grey,false,L"Расчётное распределение. Иней и ледники на поверхности в запас не входят.   U   Профиль тепла");
        rect(24,720,712,1,line);
        text(24,734,2,ink,false,L"Перемешивание   %d ↔ %d",edge+1,edge+2);
        text(736,738,0,running?warm:cold,true,running?L"Включено     R   остановить":L"Выключено     R   запустить");
        text(24,771,3,grey,false,L"Приводы делят 5 %% поглощённого солнечного потока. Ночью работа прекращается.");
        text(24,797,3,grey,false,L"Энергия всех приводов ячейки за всё время");
        text(736,797,1,warm,true,L"%.5g Дж/м²",g.work);
        SelectObject(dc,oldFont);
        for(auto font:fonts) DeleteObject(font);
        return;
    }
    if(depth>=0) {
        const int minutes=int(Sun(time).hour(p.longitude())*60.)%1440;
        text(24,16,2,ink,false,L"Температура по глубине");
        text(736,19,1,warm,true,L"%02d:%02d    %.2f°%ls  %.2f°E",minutes/60,minutes%60,
             fabs(p.latitude()/deg),p.z<0?L"S":L"N",p.longitude()/deg);
        text(24,50,0,cold,false,L"От поверхности до 500 м");
        text(736,50,3,grey,true,L"PgUp / PgDn   глубина      ·      I   атмосфера      ·      U   закрыть");
        rect(24,80,712,1,line);
        auto temp=[&](int i) {
            if(!i) return c.ground-273.15;
            const double d=soil::z[i],h=c.coverDepth();
            if(d<h) return thermal::iceAt(c,d,c.dry/densityCO2,c.waterDepth())-273.15;
            const int j=int(std::lower_bound(soil::z+1,soil::z+soil::n,d-h)-soil::z);
            const double t=j==1?thermal::baseT(c):c.node(j-1);
            return t+(c.node(j)-t)*(d-h-soil::z[j-1])/(soil::z[j]-soil::z[j-1])-273.15;
        };
        wchar_t label[32]{};
        depthLabel(label,depth);
        text(24,95,0,grey,false,L"Поверхность");
        text(24,117,2,warm,false,L"%+.2f °C",temp(0));
        text(266,95,0,grey,false,L"Глубина   %ls",label);
        text(266,117,2,cold,false,L"%+.2f °C",temp(depth));
        text(518,95,0,grey,false,L"Разница с поверхностью");
        text(518,117,2,ink,false,L"%+.2f °C",temp(depth)-temp(0));
        rect(24,159,712,1,line);
        text(24,175,0,ink,false,L"Профиль температуры, °C");
        text(462,175,3,grey,true,L"Глубина вниз");
        text(502,175,0,grey,false,L"Глубина");
        text(728,175,0,grey,true,L"Температура");
        rect(483,178,1,459,line);
        // Plot all nodes. Log(1+z/1 mm) includes z=0 without a singularity.
        double low=temp(0),high=temp(0);
        for(int i=1;i<=soil::n;++i) {
            low=fmin(low,temp(i));
            high=fmax(high,temp(i));
        }
        const double tick=fmax(1.,ceil((high-low)/3.));
        const double left=floor(low/tick)*tick;
        auto X=[&](int i) { return 94+int(round(86.*(temp(i)-left)/tick)); };
        auto Y=[](int i) { return 240+int(round(377.*log1p(1000.*soil::z[i])/log1p(1000.*soil::z[soil::n]))); };
        for(int j=0;j<=4;++j) {
            const int x=94+86*j;
            rect(x,233,1,393,line);
            text(x+13,207,1,grey,true,L"%.0f",left+j*tick);
        }
        for(int j=0;j<=soil::n;++j) {
            const double d=soil::z[j];
            if(d!=0. && d!=.002 && d!=.01 && d!=.05 && d!=.10 && d!=.5 &&
               d!=1. && d!=5. && d!=20. && d!=100. && d!=500.) continue;
            const int y=Y(j);
            rect(90,y,355,1,line);
            depthLabel(label,j);
            text(80,y-9,3,grey,true,L"%ls",label);
        }
        rect(90,Y(depth),355,1,RGB(56,112,115));
        const auto pen=CreatePen(PS_SOLID,2,cold);
        const auto oldPen=SelectObject(dc,pen);
        MoveToEx(dc,X(0),Y(0),nullptr);
        for(int i=1;i<=soil::n;++i) LineTo(dc,X(i),Y(i));
        SelectObject(dc,oldPen);
        DeleteObject(pen);
        rect(X(0)-3,Y(0)-3,7,7,warm);
        rect(X(depth)-5,Y(depth)-5,11,11,bg);
        rect(X(depth)-3,Y(depth)-3,7,7,cold);

        constexpr int rows=13;
        const int first=int(clamp(depth-rows/2,0.,soil::n+1-rows));
        for(int r=0;r<rows;++r) {
            const int i=first+r,y=213+33*r;
            if(i==depth) {
                rect(495,y-6,241,30,RGB(28,53,56));
                rect(495,y-6,2,30,cold);
            }
            const auto color=i==depth ? cold : !i ? warm : ink;
            depthLabel(label,i);
            text(507,y,1,color,false,L"%ls",label);
            text(728,y,1,color,true,L"%+.2f °C",temp(i));
        }
        rect(24,652,712,1,line);
        const double inertia=atlas().thermalInertia(p.longitude(),p.latitude());
        const auto medium=c.medium(inertia>0. ? inertia : grid()[cellIndex(p.longitude(),p.latitude())].inertia);
        const int edge=depth ? depth : 1;
        const double mid=.5*(soil::z[edge-1]+soil::z[edge]);
        const int node=int(std::lower_bound(soil::z+1,soil::z+soil::n,mid-c.coverDepth())-soil::z);
        const double flow=mid<c.coverDepth()?thermal::iceAt(c,mid,c.dry/densityCO2,c.waterDepth(),true):
            medium.k[node]*((node==1?thermal::baseT(c):c.node(node-1))-c.node(node));
        text(24,667,0,grey,false,L"Поток тепла в интервале");
        depthLabel(label,edge-1);
        text(231,667,1,ink,false,L"%ls",label);
        depthLabel(label,edge);
        text(312,667,1,ink,false,L"—  %ls",label);
        text(736,667,1,flow>0. ? warm : cold,true,L"%.4g Вт/м²   %ls",fabs(flow),
             flow>0. ? L"вглубь" : flow<0. ? L"к поверхности" : L"");
        text(24,703,0,grey,false,L"Поток из недр на глубине 500 м");
        text(736,703,1,ink,true,L"%.0f мВт/м²   к поверхности",soil::geothermal*1000.);
        rect(24,737,712,1,line);
        if(caveId>=0) {
            const auto& chamber=caverns()[caveId];
            const auto& rock=climate.at(chamber.site).subsurface;
            text(24,750,0,ink,false,L"Пещера №%d    ·    Ось на глубине %.1f м",caveId+1,chamber.axisDepth());
            text(736,750,1,cold,true,L"Стенки %+.2f °C",climate.caves[caveId].meanWall(cave::plans()[caveId])-273.15);
            text(24,778,3,grey,false,L"Профиль показывает массив рядом с полостью.");
            text(736,778,1,ink,true,L"Порода у оси %+.2f °C",soil::Contact(chamber.axisDepth()).temperature(rock)-273.15);
        } else {
            text(24,750,0,ink,false,L"Глубина отсчитывается от местной поверхности, включая лёд.");
            text(24,778,3,grey,false,L"График охватывает все уровни. У поверхности масштаб по глубине крупнее.");
        }
        text(24,803,3,grey,false,L"Оценка для точки по данным ячейки 3° × 3°. Глубинный тепловой поток принят одинаковым на Марсе.");
        SelectObject(dc,oldFont);
        for(auto font:fonts) DeleteObject(font);
        return;
    }
    text(24,16,2,ink,false,skyChart?L"Атмосфера и поверхность · ячейка 3° × 3°":L"Атмосфера и поверхность");
    text(736,19,1,warm,true,L"%.2f°%ls   %.2f°E",fabs(p.latitude()/deg),p.z<0?L"S":L"N",p.longitude()/deg);
    if(layer==layerCount-1)
        text(24,50,0,cold,false,L"Слой %d / 8     выше %.1f км над грунтом",layer+1,a.base*.001);
    else if(a.top<1500.)
        text(24,50,0,cold,false,L"Слой %d / 8     %.0f–%.0f м над грунтом",layer+1,a.base,a.top);
    else
        text(24,50,0,cold,false,L"Слой %d / 8     %.2f–%.2f км над грунтом",layer+1,a.base*.001,a.top*.001);
    text(736,50,3,grey,true,L"PgUp / PgDn   высота      ·      U   грунт      ·      I   закрыть");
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
    readout(L"Связанная вода",L"%.4g кг/м²",c.bound);
    readout(L"Водяной лёд",L"%.4g м",local.water,cold);
    readout(L"Сухой лёд",L"%.4g м",local.dry,warm);
    readout(L"Альбедо",L"%.1f %%",100*c.albedo());
    readout(L"Высота MOLA",L"%.0f м",elevation);
    rect(24,419,712,1,line);
    text(24,435,0,ink,false,L"Вся планета  ·  0");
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
            {L"0",L"6 мм",L"5 см",L"40 см",L"3 м"},
            {L"0",L"1 см",L"1 м",L"20 м",L"500 м"},
            {L"0",L"0,01",L"0,1",L"1",L"10"},
            {L"−500",L"−25",L"0",L"+25",L"+500"},
            {L"0",L"1",L"10",L"50",L"300"}
        };
        static_assert(sizeof labels/sizeof *labels==int(Chart::wind)+1);
        for(int x=0;x<=420;++x) {
            Pixel v=legendColour(x/420.,chart==Chart::balance);
            rect(290+x,568,1,9,RGB(v>>16,(v>>8)&255,v&255));
        }
        for(int i=0;i<5;++i) {
            double at=i*.25;
            if(chart==Chart::buried) {
                const double metres[]={0.,.01,1.,20.,500.};
                at=buriedScale(metres[i]);
            } else if(chart==Chart::dry) {
                const double mm[]={0.,6.,50.,400.,3000.};
                at=log1p(mm[i])/log(3001.);
            } else if(chart==Chart::water) {
                const double metres[]={0.,.001,10.,1000.,4000.};
                at=iceScale(metres[i]);
            } else if(chart==Chart::clouds) {
                const double opacity[]={0.,.01,.1,1.,cloudMax};
                at=cloudScale(opacity[i]);
            } else if(chart==Chart::balance) {
                const double flux[]={-balanceMax,-25.,0.,25.,balanceMax};
                at=balanceScale(flux[i]);
            } else if(windChart) {
                const double speed[]={0.,1.,10.,50.,windMax};
                at=windScale(speed[i]);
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
        text(24,583,3,grey,false,L"Солнечный ветер ×%.2f    Утечка %.3f кг/с    Потеряно %.1f кг",
             windFactor(sun),escapeRate(sun),climate.history.escaped);
        text(736,583,3,warm,true,L"Падения  %llu    ·    J   к кратеру",
             (unsigned long long)(climate.history.impacts-climate.history.start));
    }
    rect(24,609,712,1,line);
    if(windChart) {
        const auto v=c.wind[layer];
        text(24,618,0,ink,false,L"Скорость в слое %d",layer+1);
        text(308,618,1,cold,true,L"%.4g м/с",v.speed());
        text(376,618,0,grey,false,L"Куда дует");
        if(v.speed()>0.) text(736,618,1,ink,true,L"%ls   %.1f°",windDirection(v),windBearing(v));
        else text(736,618,1,ink,true,L"Штиль");
        text(24,645,0,grey,false,L"На восток");
        text(308,645,1,ink,true,L"%+.4g м/с",v.east);
        text(376,645,0,grey,false,L"На север");
        text(736,645,1,ink,true,L"%+.4g м/с",v.north);
        text(24,672,3,grey,false,L"Азимут от севера по часовой стрелке. Цвет — скорость ветра. Стрелки на разрезе — вдоль профиля.");
    } else if(skyChart) {
        const Sun sun(time);
        const auto d=radiationAt(climate,cellIndex(p.longitude(),p.latitude()),sun,Sky(sun));
        if(chart==Chart::clouds) {
            const auto& l=c.layers[layer];
            text(24,618,0,ink,false,L"Оптическая толщина облаков");
            text(736,618,1,cold,true,L"Столб %.4g    Слой %d  %.4g",d.cloud,layer+1,d.depth[layer]);
            text(24,645,0,grey,false,L"Вода в выбранном слое");
            text(736,645,1,ink,true,L"Лёд %.4g г/м²   Капли %.4g г/м²",1000.*(l.cloud-l.drops),1000.*l.drops);
            text(24,672,3,grey,false,L"Карта показывает сумму по высоте. Чем больше τ, тем меньше прямого света проходит через облака.");
        } else {
            text(24,618,0,ink,false,L"Баланс столба");
            text(280,618,1,d.net>=0.?warm:cold,true,L"%+.4g Вт/м²",d.net);
            text(376,618,0,grey,false,L"Баланс слоя %d",layer+1);
            text(736,618,1,d.layer[layer]>=0.?warm:cold,true,L"%+.4g Вт/м²",d.layer[layer]);
            text(24,645,0,grey,false,L"Отражено в космос");
            text(325,645,1,ink,true,L"%.4g Вт/м²",d.reflected);
            text(376,645,0,grey,false,L"ИК в космос");
            text(736,645,1,ink,true,L"%.4g Вт/м²",d.outgoing);
            text(24,672,3,grey,false,L"Плюс означает нагрев излучением, минус — охлаждение. Цветовая шкала нелинейна.");
        }
    } else if(chart==Chart::buried) {
        const auto& g=climate.at(p).strata;
        text(24,618,0,ink,false,L"Суммарная толщина чистого льда в породе");
        text(736,618,1,cold,true,L"%.5g м",g.ice()/densityIce);
        text(24,645,0,grey,false,L"Запас в ячейке 3° × 3°");
        text(736,645,1,cold,true,L"%.6g кг/м²",g.ice());
        text(24,672,3,grey,false,L"До 500 м. Ледники показаны отдельно на F10. Цвет сглажен между ячейками.   L   Разрез");
    } else if(glacier>.01 || initial>0.) {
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
        const double ti=atlas().thermalInertia(p.longitude(),p.latitude());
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
    text(736,751,3,grey,true,windChart?L"Скорость ветра, м/с":L"Средняя температура воздуха, °C");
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
        if(windChart) centreText(801,1,j==layer?cold:ink,L"%.4g",c.wind[j].speed());
        else centreText(801,1,j==layer?cold:ink,L"%+.1f",z.temperature-273.15);
    }
    SelectObject(dc,oldFont);
    for(auto font:fonts) DeleteObject(font);
}
} // namespace mars
