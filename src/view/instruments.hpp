#pragma once
#include "section.hpp"
#include <cstdarg>
#include <string>
#include <tuple>

namespace mars::probe {
using Text=std::wstring;
inline Text format(const wchar_t* pattern,...) {
    wchar_t result[256]{};
    va_list args;
    va_start(args,pattern);
    std::vswprintf(result,256,pattern,args);
    va_end(args);
    return result;
}
inline Text number(double v) {
    if(!std::isfinite(v)) return L"нет данных";
    if(v==0.) return L"0";
    if(fabs(v)<.01 || fabs(v)>=100000.) return format(L"%.3g",v);
    return format(fabs(v)<1.?L"%.4g":fabs(v)<100.?L"%.2f":L"%.5g",v);
}
inline Text place(Vec p) {
    return format(L"%.5f°%ls   %.5f°E",fabs(p.latitude()/deg),p.z<0?L"S":L"N",p.longitude()/deg);
}
inline Text title(Location p) {
    switch(p.part) {
        case Part::air: return format(L"Атмосфера   /   слой %d",p.index+1);
        case Part::gas: case Part::skin:
            return format(L"№%d   /   %ls   /   %ls",p.caveId+1,
                p.room==1?L"зал":p.room==0?L"галерея 1":L"галерея 2",p.part==Part::gas?L"Газ":faces[p.index]);
        case Part::surface: return p.crater?L"Кратер":L"Поверхность";
        case Part::rock: return rocks[p.index];
        case Part::soil: return p.depth-p.overburden>soil::z[soil::n]?L"Недра вне профиля":format(L"Грунт   /   пласт %d",soil::layer(p.depth-p.overburden)+1);
        case Part::water: return L"Водяной лёд";
        case Part::dry: return L"Сухой лёд";
        default: return L"";
    }
}
constexpr Pixel ink=0xf2eee6,muted=0xb3c3ca,teal=0x8cdfd3,orange=0xffbc82,paper=0x101a22;
struct Card {
    struct Row { Text key,value; Pixel colour; };
    std::vector<Row> rows;
    Text heading,source;
    void row(Text key,Text value,Pixel colour=ink) { rows.push_back({key,value,colour}); }
    void metric(Text key,double v,Text unit,Pixel colour=ink) {
        row(key,number(v)+(std::isfinite(v) && !unit.empty()?L" "+unit:L""),colour);
    }
    void describe(const Sample& s,bool more,bool pinned) {
        const auto& q=s.where;
        const auto f=s.env.field;
        const auto& c=s.c;
        heading=(pinned?L"◆   ":L"")+title(q);
        const bool exterior=q.part==Part::air || q.part==Part::surface;
        if(f==Field::wind && exterior)
            heading=(pinned?L"◆   ":L"")+format(L"Ветер   /   слой %d",s.windLayer()+1);
        source=q.chamber()?L"Модель полости":q.globe?L"MOLA   ·   климат 3° × 3°":
               q.frozen()?L"Толщина сглажена   ·   профиль 3° × 3°":
               q.part==Part::rock?L"Геометрия разреза":L"Ячейка 3° × 3°";
        if(f!=Field::none) {
            auto m=s.env.metric();
            if(q.globe && f==Field::buried) m.name=L"Лёд до 500 м";
            if(f==Field::clouds) m.name=q.part==Part::air?L"τ облаков в слое":L"τ облаков в столбе";
            if(f==Field::balance) m.name=q.globe?L"Баланс столба":q.part==Part::air?L"Баланс слоя":L"Баланс поверхности";
            if(f==Field::wind) m.name=L"Скорость";
            double v=s.value(f);
            if(q.globe && f==Field::dry) v=c.dry/densityCO2;
            if(q.globe && f==Field::water) v=c.ice/densityIce+polarSample(fields.glacier,q.p);
            metric(m.name,v,m.unit,teal);
            if(q.globe && fields.globeReady && fromMap(fields.chart)==f) {
                const double t=fields.sample(q.p).value;
                const double mapped=Scale(f).label(t);
                if(fabs(v-mapped)>1.e-6*fmax(1.,fabs(v)))
                    metric(L"Цвет карты ≈",mapped,m.unit,muted);
            }
            if(f==Field::dry && (q.part==Part::surface || q.frozen()))
                metric(L"T поверхности − T осажд.",s.deltaCO2(),L"К",orange);
            if(f==Field::buried && !q.globe) metric(L"Всего до 500 м",c.strata.ice()/densityIce,L"м");
        }
        if(q.globe || q.part==Part::surface || more || pinned) row(L"Место",place(q.p),muted);
        if(exterior && f==Field::wind) {
            const int j=s.windLayer();
            const auto v=c.wind[j];
            const auto& layer=s.profile.air[j];
            if(v.speed()>0.) row(L"Куда дует",format(L"%ls   %.1f°",windDirection(v),windBearing(v)),teal);
            else row(L"Куда дует",L"Штиль",teal);
            metric(L"Середина слоя",layer.centre,L"м");
            if(more) {
                metric(L"На восток",v.east,L"м/с");
                metric(L"На север",v.north,L"м/с");
                if(!q.globe) {
                    const Track track(activeSection.longitude);
                    const double along=atan2(q.p.dot(track.b),q.p.dot(track.a))*radius;
                    metric(L"Вдоль профиля",windVector(q.p,v).dot(track.tangentAt(along)),L"м/с");
                }
                metric(L"Температура слоя",layer.temperature-273.15,L"°C",orange);
                metric(L"Давление в слое",layer.pressure,L"Па");
                metric(L"Плотность",1000.*layer.density,L"г/м³");
                metric(L"Влажность",layer.relative,L"%");
                metric(L"τ облаков в слое",optics::depth(c.layers[j]),L"");
            }
            source=L"Азимут от севера по часовой стрелке";
            return;
        }
        if((q.part==Part::air || q.part==Part::surface) && (f==Field::clouds || f==Field::balance)) {
            const bool layer=q.part==Part::air;
            if(f!=Field::clouds)
                metric(layer?L"τ облаков в слое":L"τ облаков в столбе",s.value(Field::clouds),L"");
            if(f!=Field::balance)
                metric(q.globe?L"Баланс столба":layer?L"Баланс слоя":L"Баланс поверхности",s.value(Field::balance),L"Вт/м²");
            if(f==Field::clouds || more) {
                double drops=0.,ice=0.,moment=0.;
                for(int j=0;j<layerCount;++j) if(!layer || q.index==j) {
                    const auto& l=c.layers[j];
                    ice+=l.cloud-l.drops;
                    drops+=l.drops;
                    moment+=l.cloud*s.profile.air[j].centre;
                }
                metric(L"Кристаллы",1000.*ice,L"г/м²");
                metric(L"Капли",1000.*drops,L"г/м²");
                if(ice+drops>0.) metric(layer?L"Середина слоя":L"Высота по массе",moment/(ice+drops)*.001,L"км");
            }
            if(!layer && (f==Field::balance || more)) {
                const auto& r=s.radiation();
                metric(L"Отражено в космос",r.reflected,L"Вт/м²");
                metric(L"ИК в космос",r.outgoing,L"Вт/м²");
                metric(L"Свет поглощён внизу",r.absorbed,L"Вт/м²");
                metric(q.globe?L"Баланс поверхности":L"Баланс столба",q.globe?r.surface:r.net,L"Вт/м²");
            }
        }
        if(q.part==Part::surface) {
            const double elevation=atlas().elevation(q.p.longitude(),q.p.latitude());
            if(f!=Field::liquid) metric(L"Жидкая вода",c.liquid,L"кг/м²",teal);
            if(f!=Field::height) metric(L"Высота MOLA",elevation,L"м");
            if(f==Field::none || more) metric(L"Грунт",c.ground-273.15,L"°C",orange);
            if(f!=Field::pressure) metric(L"Давление у земли",Mixture(c.gas).pressure(),L"Па");
            if(more) {
                const auto p=q.p;
                const double lon=p.longitude(),lat=p.latitude(),d=tau/Atlas::w;
                const double east=(atlas().elevation(lon+d,lat)-atlas().elevation(lon-d,lat))/
                                  (2.*radius*d*fmax(1.e-8,cos(lat)));
                const double north=(atlas().elevation(lon,lat+d)-atlas().elevation(lon,lat-d))/(2.*radius*d);
                const double pressure=Mixture(c.gas).pressure();
                const auto& layer=c.layers[0];
                metric(L"Давление пара",pressure*Mixture(layer.gas).fraction(layer.gas[Vapour],Vapour),L"Па");
                if(pressure>=water::pt) metric(L"Кипение H₂O",water::boiling(pressure)-273.15,L"°C");
                else row(L"Фаза H₂O",L"Ниже тройной точки",teal);
                if(c.sheetMass()>0. && c.dry==0.) metric(L"Поверхность ледника",c.glacierT-273.15,L"°C");
                metric(L"Уклон MOLA",atan(hypot(east,north))/deg,L"°");
                metric(L"Альбедо",c.albedo()*100.,L"%");
                metric(L"Воздух",c.nearAir-273.15,L"°C");
                if(f!=Field::dry) metric(L"Сухой лёд в ячейке",c.dry/densityCO2,L"м");
                metric(L"Порог CO₂",dryPoint(Mixture(c.gas).partial(c.gas[CO2],CO2))-273.15,L"°C");
            }
        } else if(q.part==Part::rock) {
            metric(L"Ширина",100.*q.width,L"см");
            metric(L"Высота профиля",100.*q.height,L"см");
            const auto body=thermal::fragment(q.index,q.width,q.height);
            const auto state=s.block();
            if(f!=Field::temp) metric(L"Оболочка",state.skin-273.15,L"°C",orange);
            metric(L"Сердцевина",state.core-273.15,L"°C");
            metric(L"Масса ≈",body.mass(),L"кг");
            source=q.buriedRock?L"В толще · температура пласта":
                   q.caveId>=0?L"Оценка по группе на дне пещеры":L"Оценка по размеру и породе · 3° × 3°";
            if(more) {
                metric(L"Объём ≈",body.shape.volume,L"м³");
                metric(L"Контакт ≈",body.shape.contact,L"м²");
                metric(L"Теплоёмкость",body.heatCapacity(),L"Дж/К");
                metric(L"Энергия ≈",body.energy(state),L"Дж");
            }
        } else {
            metric(q.part==Part::air?L"Над поверхностью":L"Глубина",fabs(q.depth),L"м");
            if(f!=Field::temp) metric(L"Температура",s.temperature()-273.15,L"°C",orange);
            if(q.atmosphere()) {
                if(f!=Field::pressure) metric(L"Давление",s.value(Field::pressure),L"Па");
                if(f!=Field::humidity) metric(L"Влажность",s.value(Field::humidity),L"%");
                if(q.part==Part::air) source=L"Середина слоя по массе   ·   3° × 3°";
                if(more) {
                    metric(L"Плотность",1000.*s.value(Field::density),L"г/м³");
                    for(auto gas:{CO2,N2,Argon,O2,Vapour}) metric(gases[gas].name,s.gasPercent(gas),L"%");
                }
            } else if(q.part==Part::skin) {
                if(f!=Field::liquid) metric(L"Жидкая вода",s.value(Field::liquid),L"кг/м²",teal);
                metric(L"Иней",1000.*s.value(Field::water)*densityIce,L"г/м²");
                metric(L"Свет на поверхности",s.value(Field::solar),L"Вт/м²");
                if(more) {
                    const auto rock=s.zone().average(s.chamber(),q.index);
                    metric(L"В породе · 10 см",rock.middle-273.15,L"°C");
                    metric(L"В породе · 20 см",rock.inner-273.15,L"°C");
                }
                source=L"Среднее по поверхности камеры";
            } else if(q.frozen()) {
                if(f!=Field::water) metric(L"Лёд H₂O",s.ice.water,L"м");
                if(f!=Field::dry) metric(L"Лёд CO₂",s.ice.dry,L"м");
                if(more) {
                    metric(L"Теплопроводность",s.value(Field::conductivity),L"Вт/(м·К)");
                    metric(L"Поток вниз",s.value(Field::flow),L"Вт/м²");
                    metric(L"Теплоёмкость",q.part==Part::dry?gases[CO2].cp:soil::waterCp,L"Дж/(кг·К)");
                }
            } else if(s.rockDepth()<=soil::z[soil::n]) {
                const auto& bed=s.material();
                if(f!=Field::liquid) metric(L"Жидкая вода",bed.liquid,L"кг/м²",teal);
                metric(L"Пар в порах",bed.vapour,L"кг/м²");
                metric(L"Лёд в пласте",bed.ice(),L"кг/м²");
                const int main=int(std::max_element(bed.kg.begin(),bed.kg.end())-bed.kg.begin());
                if(more) {
                    metric(L"Свободные поры",s.value(Field::pores),L"%");
                    metric(L"Теплопроводность",s.value(Field::conductivity),L"Вт/(м·К)");
                    metric(L"Поток вниз",s.value(Field::flow),L"Вт/м²");
                    for(int i=0;i<soil::grains;++i) metric(grains[i],100.*bed.kg[i]/bed.mass(),L"%");
                } else metric(grains[main],100.*bed.kg[main]/bed.mass(),L"%");
                source=L"Профиль 3° × 3°   ·   T по глубине";
            }
        }
        if((q.frozen() || q.part==Part::surface) && polarSample(fields.glacier,q.p)>0.) {
            if(q.part==Part::surface && f!=Field::water) metric(L"Ледник",polarSample(fields.glacier,q.p),L"м");
            metric(L"Течение",s.env.state.sheet.motion(q.p,s.env.state.cells).mmPerYear,L"мм/год");
        }
        if(q.crater>0.) {
            metric(L"Диаметр чаши",q.crater,L"м");
            metric(L"От гребня до дна ≈",.178*q.crater,L"м");
            metric(L"Возраст",fmax(0.,s.env.sun.time-q.impactTick*6.)/solSeconds,L"сол");
        }
    }
};
// Glyphs and colour bands are the same alpha rectangles on CPU and D3D11.
// Only the text cache talks to GDI. No desktop DC is needed for rendering.
struct HUD {
    Overlay& canvas;
    int w,h;
    static constexpr int pad=12;
    void box(int x,int y,int width,int height,Pixel col,unsigned alpha=256) {
        if(width>0 && height>0) canvas.hud.push_back({x,y,width,height,col,alpha});
    }
    int label(int x,int base,const Text& value,Pixel colour,int limit,bool draw=true,bool big=false) {
#ifdef _WIN32
        static OrbitFont normal(15),heading(17);
        auto& font=big?heading:normal;
        const int left=x;
        for(wchar_t c:value) {
            const auto& g=font.letter(c);
            if(x+g.advance>limit) break;
            if(draw) for(const auto& r:g.runs) box(x+r.x,base+r.y,r.w,1,colour,r.alpha);
            x+=g.advance;
        }
        return x-left;
#else
        (void)x; (void)base; (void)colour; (void)limit; (void)draw; (void)big;
        return int(value.size())*8;
#endif
    }
    int extent(const Text& s) { return label(0,0,s,ink,10000,false); }
    void panel(int x,int y,int width,int height,Pixel accent) {
        box(x+3,y+4,width,height,0x000000,60);
        box(x,y,width,height,paper,247);
        box(x,y,3,height,accent);
        box(x+3,y,width-3,1,0x30414a);
    }
    void mark(int x,int y,Pixel accent) {
        for(int i:{-1,1}) {
            box(x+i*7-3,y-1,7,3,paper); box(x-1,y+i*7-3,3,7,paper);
            box(x+i*7-2,y,5,1,accent); box(x,y+i*7-2,1,5,accent);
        }
    }
    // One antialiased glyph shared by the CPU and D3D overlays. The dark
    // outline keeps direction visible at either end of the colour scale.
    void arrow(int x,int y,double u,double v) {
        const double speed=hypot(u,v);
        if(!(speed>0.)) return;
        u/=speed; v/=speed;
        const double half=5.5+7.*saturate(windScale(speed));
        const int reach=int(ceil(half))+2;
        for(int j=-reach;j<=reach;++j) for(int i=-reach;i<=reach;++i) {
            const double a=i*u+j*v,b=fabs(j*u-i*v);
            const double d=fmax(0.,fabs(a)-half);
            const double t=saturate(((half-a)*5.+b*3.5)/37.25);
            const double da=half-a-5.*t,db=b-3.5*t;
            const double r2=fmin(d*d+b*b,da*da+db*db);
            if(r2>=4.) continue;
            const double r=sqrt(r2);
            box(x+i,y+j,1,1,mix(paper,ink,saturate(1.45-r)),unsigned(228.*saturate(2.-r)));
        }
    }
    int card(const Card& card,const Controls& ui,bool pinned,int avoid) {
        const int width=std::min(w-16,310);
        const int count=std::min(int(card.rows.size()),std::max(1,(h-84)/20));
        const int height=64+20*count;
        const int safeRight=w-(canvas.layer.empty()?0:176);
        int x=pinned?8:std::max(8,ui.x+width+28<safeRight?ui.x+18:ui.x-width-18);
        if(!pinned && avoid && x<width+16 && w>2*width+32 && ui.x<width+12)
            x=width+16;
        int y=pinned?8:std::max(8,ui.y+height+28<h?ui.y+18:ui.y-height-18);
        if(!pinned && avoid && x<width+16 && y<avoid && avoid+height<h) y=avoid;
        const int right=x+width-pad;
        panel(x,y,width,height,pinned?orange:teal);
        label(x+pad,y+22,card.heading,pinned?orange:teal,right,true,true);
        box(x+pad,y+30,width-2*pad,1,0x3c5059);
        for(int i=0;i<count;++i) {
            const auto& r=card.rows[i];
            const int last=right-extent(r.value),base=y+49+i*20;
            label(x+pad,base,r.key,muted,last-7);
            label(last,base,r.value,r.colour,right);
        }
        label(x+pad,y+height-10,card.source,muted,right);
        return y+height+6;
    }
    void legend(const Context& env,const Scale& scale,const Controls& ui,double value,bool data) {
        const int width=161,x=w-width-10,y=10;
        const bool wind=scale.field==Field::wind;
        const int height=std::min(338,h-20),length=height-(wind?139:119);
        if(length<60) return;
        panel(x,y,width,height,teal);
        auto m=env.metric();
        const int right=w-16;
        label(x+pad,y+23,wind?L"Скорость ветра":m.name,ink,right,true,true);
        const auto mode=scale.adaptive?L"авто":scale.logarithmic()?L"лог.":scale.field==Field::balance?L"asinh":L"фикс.";
        label(x+pad,y+44,Text(*m.unit?m.unit:L"безразм.")+L"   ·   "+mode,teal,right);
        int top=y+61;
        for(int k=0;k<=length;++k) box(x+pad,top+k,15,1,legendColour(1.-double(k)/length,scale.field==Field::balance));
        for(int i=0;i<=4;++i) {
            const int row=top+length-i*length/4;
            box(x+28,row,6,1,muted);
            const double v=scale.label(.25*i);
            label(x+39,row+5,scale.hi-scale.lo<.1?format(L"%.7g",v):number(v),muted,right);
        }
        Text read=L"Нет данных";
        if(std::isfinite(value)) {
            const double t=scale.position(value);
            const int row=top+length-int(round(saturate(t)*length));
            box(x+8,row-2,22,5,paper); box(x+8,row-1,22,3,orange);
            read=(t>1.?L"↑ ":t<0.?L"↓ ":L"")+number(value)+L" "+m.unit;
        } else if(data && ui.x<0) read=L"Наведите курсор";
        label(x+pad,y+height-(wind?48:28),read,orange,right);
        if(wind) {
            arrow(x+pad+11,y+height-33,10.,0.);
            label(x+pad+28,y+height-28,L"вдоль разреза",muted,right);
        }
        label(x+pad,y+height-9,L"Q шкала   Z слой",muted,right);
    }
};
struct Instruments {
    Controls ui;
    Overlay canvas;
    Section section;
    Location hover;
    Scale scale{Field::none};
    double reading=missing;
    // The observer can move independently of the climate and camera.
    // Reuse the physical slice and all colour bands between publications.
    using Key=std::tuple<int,int,unsigned,unsigned,double,double,double,double,
                         Field,int,bool,bool,int>;
    Key previous{};
    bool cached=false;

    bool nearCursor(int x,int y) const {
        return ui.visible && ui.x>=0 && ui.y>=0 && hypot(x-ui.x,y-ui.y)<25.;
    }
    void globeWind(HUD& hud,const Climate& state,const GlobeView& view) {
        // Project true east and north on the visible disk, including at the
        // seam. Uniform screen sampling avoids an unreadable polar cluster.
        const int spacing=std::max(34,std::min(hud.w,hud.h)/21);
        for(int y=spacing/2;y<hud.h-14;y+=spacing) {
            const int start=(y/spacing)%2 ? spacing : spacing/2;
            for(int x=start;x<hud.w-14;x+=spacing) {
                Vec p{};
                if(nearCursor(x,y) || hypot(x+.5-view.cx,y+.5-view.cy)>view.r-15. ||
                   !view.pick(x+.5,y+.5,p)) continue;
                const Vec velocity=windVector(p,state.at(p).wind[fields.windLayer]);
                hud.arrow(x,y,velocity.dot(view.right),-velocity.dot(view.up));
            }
        }
    }
    void sectionWind(HUD& hud,const Context& env,const Camera& cam) {
        // Project onto the tangent of this particular cut. The model has
        // horizontal velocities only. Do not invent a vertical component.
        const Track track(activeSection.longitude);
        for(int x=36;x<hud.w-18;x+=72) {
            if(section.mesh.edge[x].bottom<=section.mesh.edge[x].top) continue;
            const Slice s(section.mesh,section.view,cam,x,false);
            const auto& pr=section.profile(env.state,s.p);
            for(int j=0;j<layerCount;++j) {
                const auto& air=pr.air[j];
                const double top=j==layerCount-1?air.centre:air.top;
                const double a=fmax(0.,s.screen(-top)),b=fmin(hud.h,s.screen(-air.base));
                if(b-a<20.) continue;
                const int y=int((a+b)*.5);
                if(nearCursor(x,y)) continue;
                const Vec velocity=windVector(s.p,pr.c.wind[j]);
                const double along=velocity.dot(track.tangentAt(s.x));
                if(fabs(along)<=1.e-12*pr.c.wind[j].speed()) continue;
                const double angle=(s.x-cam.x)/radius;
                hud.arrow(x,y,along*cos(angle),along*sin(angle));
            }
        }
    }

    void arrows(HUD& hud,const Context& env,const Camera& cam) {
        // The diffusion solver only resolves vertical transport. Arrows are
        // sampled on the rock side of each interface and never cross a void.
        const auto& mesh=section.mesh;
        for(int x=42;x<mesh.w-18;x+=84) {
            if(mesh.edge[x].bottom<=mesh.edge[x].top) continue;
            const Slice s(mesh,section.view,cam,x,false);
            const auto& pr=section.profile(env.state,s.p);
            int next=0;
            for(int y=std::max(14,int(ceil(s.top))+14);y<mesh.h-14 && y<section.view.cy-14;y=next) {
                next=y+54;
                const double d=s.depth(y+.5);
                if(d>soil::z[soil::n]+s.ice.dry+s.ice.water) break;
                const auto p=s.locate(d,pr);
                if(p.part!=Part::soil && !p.frozen()) continue;
                if(s.cut.id>=0 && d+14./s.ppm>=s.cut.roof-s.lip && d-14./s.ppm<=s.cut.floor+s.lip) continue;
                const auto q=Sample(env,pr,p,s.ice).value(Field::flow);
                if(!std::isfinite(q) || q==0.) continue;
                const int dir=q>0.?1:-1;
                hud.box(x-2,y-9,5,19,paper,152);
                hud.box(x-1,y-9,3,19,ink);
                for(int i=0;i<6;++i) hud.box(x-i,y+dir*(12-i),2*i+1,1,ink);
            }
        }
    }
    void marker(HUD& hud,const Orbit& orbit,const Camera& cam,double time) const {
        const auto& loc=ui.pin;
        if(!loc.valid()) return;
        double x,y;
        if(orbit.enabled) {
            const GlobeView g(orbit,time,hud.w,hud.h);
            if(loc.p.dot(g.front)<0.) return;
            x=g.cx+g.r*loc.p.dot(g.right);
            y=g.cy-g.r*loc.p.dot(g.up);
        } else {
            const Track track(activeSection.longitude);
            const auto& v=section.view;
            if(fabs(cross(track.a,track.b).dot(loc.p))*radius*v.scale>1.) return;
            const double site=atan2(loc.p.dot(track.b),loc.p.dot(track.a))*radius;
            const double angle=(site-cam.x)/radius;
            const double r=(radius+Relief(1./v.scale).height(site)-loc.depth)*v.scale;
            x=hud.w*.5+r*sin(angle); y=v.cy-r*cos(angle);
        }
        if(x>=0. && y>=0. && x<hud.w && y<hud.h) hud.mark(int(x),int(y),orange);
    }
    void prepare(int w,int h,const Climate& state,const Orbit& orbit,const Camera& cam,
                 double seconds,double display,double threshold=1.1) {
        canvas.hud.clear(); hover={}; reading=missing;
        const Key key{w,h,activeSection.revision,fields.revision,cam.x,cam.span,cam.shift,threshold,
                      ui.field(orbit.enabled),ui.species,ui.adaptive,ui.lines,ui.opacity};
        const bool rebuild=orbit.enabled || !cached || key!=previous;
        if(rebuild) { section.clear(); canvas.reset(); cached=false; }
        const Field f=ui.field(orbit.enabled);
        if(orbit.target || w<2 || h<2) return;
        const bool point=ui.visible && ui.x>=0 && ui.y>=0 && ui.x<w && ui.y<h;
        const bool layer=!orbit.enabled && f!=Field::none;
        if(!point && !ui.pin.valid() && !layer && f!=Field::wind) return;
        const Context env(state,seconds,f,ui.species);
        HUD hud{canvas,w,h};
        if(orbit.enabled) {
            const GlobeView view(orbit,display,w,h);
            if(f==Field::wind) globeWind(hud,state,view);
            Vec p{};
            if(point && view.pick(ui.x+.5,ui.y+.5,p) &&
                (fields.chart!=Chart::natural || !pickMoon(view,Sky(Sun(display)),ui.x+.5,ui.y+.5)))
                hover=Location::surface(p);
        } else if(section.mesh.resize(w,h,false)) {
            hover=section.scan(env,cam,ui,threshold,rebuild);
            previous=key; cached=true;
            if(!point) hover={};
        }
        if(ui.request) {
            ui.pin=hover;
            ui.request=false;
        }
        scale=Scale(f);
        const bool hasData=section.minimum<=section.maximum;
        if(layer) {
            if(ui.adaptive) scale.fit(section.minimum,section.maximum);
            if(rebuild) section.colour(canvas,scale,ui);
            if(f==Field::wind) sectionWind(hud,env,cam);
            if(ui.arrows) arrows(hud,env,cam);
        }
        marker(hud,orbit,cam,display);
        int avoid=0;
        auto inspect=[&](Location q,bool pinned) {
            if(!q.valid()) return;
            const auto& pr=section.profile(state,q.p);
            if(q.part==Part::air) q.index=pr.layer(-q.depth);
            if(pinned && (q.frozen() || q.part==Part::soil)) {
                const auto dep=fields.section(q.p);
                q.overburden=dep.dry+dep.water;
                q.part=q.depth<dep.dry ? Part::dry : q.depth<q.overburden ? Part::water : Part::soil;
            }
            const Sample s(env,pr,q,fields.section(q.p));
            Card card;
            card.describe(s,ui.expanded,pinned);
            if(!pinned) reading=s.value(f);
            if(pinned || !ui.pin.valid() || w>=680 || h>=520)
                avoid=hud.card(card,ui,pinned,avoid);
        };
        if(layer) {
            if(hover.valid()) reading=Sample(env,section.profile(state,hover.p),hover,fields.section(hover.p)).value(f);
            hud.legend(env,scale,ui,reading,hasData);
        }
        const bool same=ui.pin.valid() && hover.valid() && ui.pin.part==hover.part &&
            fabs(ui.pin.depth-hover.depth)<1.e-6 && ui.pin.p.dot(hover.p)>1.-1.e-15;
        if(hover.valid()) hud.mark(ui.x,ui.y,teal);
        inspect(ui.pin,true);
        if(!same) inspect(hover,false);
    }
};
} // namespace mars::probe
