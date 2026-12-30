#pragma once
#include "../view/maps.hpp"

namespace mars::stats {
struct Page {
    int tab=0,row=0,window=0;
    int rows() const { return tab==3?3*gasCount+3:tab==0?11:tab==1?10:tab==2?10:25; }
    void turn(int sign) { tab=(tab+sign+5)%5; row=0; }
    void select(int sign) { row=(row+sign+rows())%rows(); }
    void span() { window=(window+1)%5; }
};
struct Choice {
    int key;
    const wchar_t* name;
    const wchar_t* unit;
    double factor=1.;
};
inline Choice field(Page menu,int row) {
    constexpr Choice globe[]={
        {Ground,L"Поверхность · средняя по площади",L"°C"},
        {Coldest,L"Самая холодная ячейка",L"°C"},
        {Hottest,L"Самая тёплая ячейка",L"°C"},
        {Air,L"Средняя температура воздушных колонок",L"°C"},
        {Pressure,L"Среднее давление у поверхности",L"Па"},
        {Albedo,L"Доля отражённого света",L"%"},
        {IceArea,L"Площадь водяного льда",L"км²"},
        {Mass,L"Масса атмосферы",L"кг"},
        {Water,L"Весь запас H₂O",L"кг"},
        {Carbon,L"Весь запас CO₂",L"кг"},
        {Greenhouse,L"Поверхность − эффективная температура излучения",L"К"}};
    constexpr Choice solar[]={
        {Flux,L"Поток на орбите Марса",L"Вт/м²"},
        {Distance,L"Расстояние до Солнца",L"млн км",1.e-6},
        {Sunlight,L"На верхней границе атмосферы",L"ПВт",1.e-15},
        {Shadow,L"Потеря света при затмениях спутниками",L"ТВт",1.e-12},
        {Reflected,L"Отражено в космос",L"ПВт",1.e-15},
        {InAir,L"Поглощено атмосферой",L"ПВт",1.e-15},
        {OnLand,L"Поглощено поверхностью и объектами",L"ПВт",1.e-15},
        {Absorbed,L"Всего поглощено",L"ПВт",1.e-15},
        {Infrared,L"Исходящее тепловое излучение",L"ПВт",1.e-15},
        {Net,L"Радиационный баланс на единицу площади",L"Вт/м²"}};
    constexpr Choice energy[]={
        {Net,L"Радиационный баланс",L"Вт/м²"},
        {Sunlight,L"Солнечная мощность после затмений",L"ПВт",1.e-15},
        {Reflected,L"Отражённый свет",L"ПВт",1.e-15},
        {Infrared,L"Тепловые потери в космос",L"ПВт",1.e-15},
        {Geo,L"Поступление тепла из недр",L"ТВт",1.e-12},
        {LostHeat,L"Энергия ушедшего газа за секунду",L"Вт"},
        {LatentSol,L"Фазовые переходы у поверхности за последний сол",L"Дж"},
        {BodyHeat,L"Тепло в камнях и осыпях",L"Дж"},
        {Stored,L"Изменение запаса энергии с начала наблюдений",L"Дж"},
        {Residual,L"Невязка баланса с начала наблюдений",L"Дж"}};
    constexpr Choice frost[]={
        {Water,L"Вся вода планеты",L"кг"},
        {Ocean,L"Эквивалент глобального океана",L"м"},
        {Liquid,L"Жидкая вода · всего",L"кг"},
        {SurfaceLiquid,L"Жидкость на поверхности",L"кг"},
        {BedLiquid,L"Жидкость в пластах",L"кг"},
        {CaveLiquid,L"Жидкость в пещерах",L"кг"},
        {CloudLiquid,L"Капли в облаках",L"кг"},
        {GroundIce,L"Поровый и пластовый лёд",L"кг"},
        {GroundVapour,L"Пар в порах",L"кг"},
        {Frozen,L"Ледники и поверхностный иней H₂O",L"кг"},
        {Buried,L"Вода в пластах, включая пар",L"кг"},
        {Bound,L"Связанная вода",L"кг"},
        {Caves,L"Иней в пещерах",L"кг"},
        {Steam,L"Пар в атмосфере и полостях",L"кг"},
        {Cloud,L"Взвешенный лёд в облаках",L"кг"},
        {Condense,L"Конденсация и осаждение H₂O",L"кг/с"},
        {Sublime,L"Испарение и сублимация H₂O",L"кг/с"},
        {DryIn,L"Осаждение CO₂",L"кг/с"},
        {DryOut,L"Сублимация CO₂",L"кг/с"},
        {NorthIce,L"Северная шапка H₂O",L"кг"},
        {SouthIce,L"Южная шапка H₂O",L"кг"},
        {NorthDry,L"Северная шапка CO₂",L"кг"},
        {SouthDry,L"Южная шапка CO₂",L"кг"},
        {NorthArea,L"Площадь северной шапки",L"км²"},
        {SouthArea,L"Площадь южной шапки",L"км²"}};
    if(menu.tab==0) return globe[row];
    if(menu.tab==1) return solar[row];
    if(menu.tab==2) return energy[row];
    if(menu.tab==4) return frost[row];
    if(row==3*gasCount) return {Mass,L"Масса наружной атмосферы",L"кг"};
    if(row==3*gasCount+1) return {Escape,L"Ушло в космос с начала моделирования",L"кг"};
    if(row==3*gasCount+2) return {EscapeRate,L"Потеря газа за секунду",L"кг/с"};
    return {GasStart+row,gases[row%gasCount].name,row<gasCount?L"кг":row<2*gasCount?L"%":L"Па"};
}

template<class Rect,class Text>
inline void dashboard(const Climate& world,Page menu,double time,Rect rect,Text text) {
    constexpr COLORREF fg=RGB(240,239,231),dim=RGB(164,184,190),aqua=RGB(104,218,208),
        warm=RGB(250,177,106),gridLine=RGB(48,63,69),active=RGB(30,58,63),dark=RGB(14,20,25);
    constexpr const wchar_t* tabs[]={L"Планета",L"Солнце",L"Энергия",L"Атмосфера",L"Вода и лёд"};
    constexpr const wchar_t* periods[]={L"1 сол",L"10 солов",L"¼ года",L"1 год",L"Вся история"};
    const auto& archive=world.archive;
    const auto& p=archive.recent.last();
    const double now=p[Time];
    text(24,14,2,fg,false,L"Марс   /   Статистика планеты");
    text(736,18,1,warm,true,L"Сол %.2f   Ls %.2f°",now/solSeconds,Sun(now).ls/deg);
    text(24,49,3,dim,false,L"PgUp / PgDn   вкладка        7 / 8   показатель        9   период        0   закрыть");
    for(int k=0;k<5;++k) {
        const int x=24+k*143;
        rect(x,80,140,35,k==menu.tab?active:dark);
        if(k==menu.tab) rect(x,112,140,3,aqua);
        text(x+16,88,0,k==menu.tab?aqua:dim,false,L"%ls",tabs[k]);
    }
    const Choice chosen=field(menu,menu.row);
    auto highlight=[&](int x,int y,int w) {
        rect(x,y-3,w,24,active); rect(x,y-3,3,24,aqua);
    };
    if(menu.tab==3) {
        text(32,128,3,dim,false,L"Газ");
        text(311,128,3,dim,true,L"Масса, кг");
        text(500,128,3,dim,true,L"Мольная доля, %");
        text(725,128,3,dim,true,L"Доля давления, Па");
        for(int j=0;j<gasCount;++j) {
            const int y=154+22*j;
            text(32,y,0,fg,false,L"%ls",gases[j].name);
            for(int col=0;col<3;++col) {
                const int right=col==0?311:col==1?500:725;
                const int id=j+col*gasCount;
                if(id==menu.row) highlight(right-165,y,176);
                text(right,y,1,id==menu.row?aqua:fg,true,L"%.7g",p[GasStart+id]);
            }
        }
        rect(24,398,712,1,gridLine);
    }
    const int first=menu.tab==3?3*gasCount:menu.tab==4?std::clamp(menu.row-6,0,menu.rows()-13):0;
    const int rows=std::min(menu.rows()-first,13);
    const int pitch=menu.tab==4?26:30;
    for(int i=0;i<rows;++i) {
        const int n=first+i,y=(menu.tab==3?407:132)+i*pitch;
        const auto m=field(menu,n);
        if(n==menu.row) highlight(24,y,712);
        text(33,y,0,n==menu.row?aqua:fg,false,L"%ls",m.name);
        text(724,y,1,n==menu.row?aqua:fg,true,L"%.7g %ls",p[m.key]*m.factor,m.unit);
    }
    if(!menu.tab) {
        text(28,469,3,dim,false,L"Масса 6,4169 × 10²³ кг    ·    R 3 396 км    ·    g 3,71 м/с²    ·    Год 668,59 сола");
        text(28,490,3,dim,false,L"Сол 24 ч 39 мин 35 с   ·   Средние взвешены по площади, экстремумы по ячейкам");
    } else if(menu.tab==1) {
        text(28,451,3,dim,false,L"Поток дан на площадку поперёк лучей. Мощности просуммированы по всей планете.");
        text(28,477,3,dim,false,L"Влияют орбита, вращение, заслонение спутниками и отражение света льдом.");
    } else if(menu.tab==2) {
        text(28,451,3,dim,false,L"Плюс означает накопление. Теплота фазовых переходов входит во внутренний обмен.");
        text(28,477,3,dim,false,L"Невязка равна изменению запаса минус интеграл внешних потоков.");
    } else if(menu.tab==4) {
        text(28,481,3,dim,false,L"Показатели %d–%d из %d   ·   Шапки от 45° широты   ·   7 / 8   листать",first+1,first+rows,menu.rows());
    } else text(28,490,3,dim,false,L"Доли давления рассчитаны для суммарной смеси без подземного газа.");
    rect(24,519,712,1,gridLine);
    text(24,532,0,fg,false,L"%ls  ·  %ls",chosen.name,chosen.unit);
    text(736,532,1,warm,true,L"%.7g",p[chosen.key]*chosen.factor);
    for(int i=0;i<5;++i) {
        int x=24+i*143;
        rect(x,562,140,26,menu.window==i?active:dark);
        text(x+14,565,3,menu.window==i?aqua:dim,false,L"%ls",periods[i]);
    }
    double lo=INFINITY,hi=-INFINITY,left=now;
    int points=0;
    archive.visit(now,menu.window,[&](const Point& v){
        left=fmin(left,v[Time]); ++points;
        const double q=v[chosen.key]*chosen.factor;
        lo=fmin(lo,q); hi=fmax(hi,q);
    });
    rect(141,601,595,141,dark);
    if(points>1) {
        for(int i=0;i<3;++i) {
            rect(141,603+68*i,595,1,gridLine);
            text(130,594+68*i,1,dim,true,L"%.6g",hi-(hi-lo)*i*.5);
        }
        int lastX=-1,lastY=0;
        archive.visit(now,menu.window,[&](const Point& v){
            const int x=143+int(round(589.*(v[Time]-left)/(now-left)));
            const int y=hi==lo?671:739-int(round(136.*(v[chosen.key]*chosen.factor-lo)/(hi-lo)));
            if(lastX>=0) {
                const int steps=std::max(1,std::max(x-lastX,abs(y-lastY)));
                for(int i=0;i<steps;++i) rect(lastX+i*(x-lastX)/steps,lastY+i*(y-lastY)/steps,2,2,aqua);
            }
            lastX=x; lastY=y;
        });
        rect(lastX-2,lastY-2,5,5,warm);
        text(141,747,3,dim,false,L"Сол %.3f",left/solSeconds);
        text(736,747,3,dim,true,L"Сол %.3f",now/solSeconds);
    } else text(182,660,0,dim,false,L"Первая точка записана. Продолжите ход времени.");
    text(24,778,3,dim,false,L"Снимок %.0f с назад   ·   %d точек   ·   Мощности и расходы усреднены за интервал",time-now,points);
    text(24,803,3,dim,false,L"На первом снимке потоки оценены по начальному состоянию. Дальняя история прореживается.");
}
} // namespace mars::stats
