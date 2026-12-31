#define WIN32_LEAN_AND_MEAN
#define NOMINMAX
#include "../../platform/resources.hpp"
#include <windows.h>
#include <windowsx.h>
#include <memory>
#include <string>
#include "../../render/d3d.hpp"
#include "../../storage/save.hpp"
#include "../../tools/co2_benchmark.hpp"
#include <sstream>
#include <fstream>
#include "../../runtime/session.hpp"
#include "../../ui/panel.hpp"

namespace {
namespace fs=std::filesystem;
constexpr wchar_t title[]=L"Марс · v0.22.0";
std::unique_ptr<mars::DirectRenderer> gpu;
mars::co2::DirectCompute co2Device;
std::unique_ptr<mars::Climate::Hybrid> hybrid;
bool co2Warp=false;
std::unique_ptr<mars::Simulation> sim;
mars::StoneCache cache;
mars::Detail detail;
fs::path slot,autosave;
bool diagnostics=false,warp=false,protectAuto=false;
const wchar_t* notice=nullptr;
ULONGLONG noticeEnd=0,lastReport=0;
double frameMs=0,fps=0;
unsigned frames=0;
bool reduced=false;
mars::Surface image;
mars::Camera camera;
mars::Orbit orbit;
double shownTime=0;
mars::probe::Instruments instruments;
auto& cursor=instruments.ui;
POINT pressed{};
bool moved=false;
mars::ScaleMode scaleMode=mars::ScaleMode::ruler;
bool dirty=true, dragging=false, ticking=false;
bool keys[256]{};
POINT previous{};
double targetSpan = camera.span, focus=0;
ULONGLONG updated=0;

std::unique_ptr<mars::Simulation::Frame> frame;
HWND panel=nullptr;
int selectedLayer=0,selectedDepth=mars::soil::tenCm;
bool soilView=false,geologyView=false,caveView=false;
int inspected=0,selectedRoom=1;
bool planetView=false;
mars::stats::Page statistics;
int bedIndex=2;
// Only presentation state is retained by the window.
struct JumpView { int event; double phase; };
std::unique_ptr<JumpView> jump;
mars::Chart chart=mars::Chart::natural;

mars::Vec centerPoint(double time) {
    if(orbit.enabled && orbit.target) return mars::unit(mars::moons[orbit.target-1].at(time));
    return orbit.enabled ? mars::radial(orbit.facing(time),orbit.latitude) :
                           mars::Track(mars::activeSection.longitude).at(camera.x);
}
mars::Simulation::Sample refreshFields() {
    if(sim->readFrame(*frame) || mars::fields.chart!=chart || (orbit.enabled && !mars::fields.globeReady) ||
       (chart==mars::Chart::wind && mars::fields.windLayer!=selectedLayer))
        mars::fields.update(frame->climate(),chart,frame->info().seconds,orbit.enabled,selectedLayer);
    else mars::fields.updateTrack();
    return frame->info();
}
LRESULT CALLBACK panelProc(HWND w,UINT msg,WPARAM key,LPARAM data) {
    if(msg==WM_ERASEBKGND) return 1;
    if(msg==WM_CLOSE) { ShowWindow(w,SW_HIDE); return 0; }
    if(msg==WM_KEYDOWN || msg==WM_SYSKEYDOWN) {
        if(key==VK_ESCAPE || key=='0' || (key>='5' && key<='9') || key=='N' || key=='Q' || key=='Z' || key=='H' || key=='X' || key=='F' || key==VK_F12 || key=='V' || key=='K' || key=='L' || key=='R' || key=='I' || key=='U' || key=='T' || key=='Y' || key=='C' || key=='G' || key=='O' || key=='P' || key=='B' || key=='J' || key=='E' || key==VK_OEM_PERIOD ||
           key==VK_OEM_COMMA || key==VK_PRIOR || key==VK_NEXT || (key>=VK_F2 && key<=VK_F11) || key==VK_SPACE) {
            PostMessageW(GetWindow(w,GW_OWNER),msg,key,data);
            return 0;
        }
    }
    if(msg!=WM_PAINT) return DefWindowProcW(w,msg,key,data);
    PAINTSTRUCT paintInfo{};
    HDC dc=BeginPaint(w,&paintInfo);
    RECT client{}; GetClientRect(w,&client);
    HDC buffer=CreateCompatibleDC(dc);
    HBITMAP imageBuffer=CreateCompatibleBitmap(dc,mars::panelWidth,mars::panelHeight);
    auto previousBitmap=SelectObject(buffer,imageBuffer);
    const auto sample=refreshFields();
    const int cave=soilView && !orbit.enabled && camera.span<18000. ? mars::cavityAt(camera.x).id : -1;
    const bool showChart=orbit.enabled || chart==mars::Chart::clouds || chart==mars::Chart::balance || chart==mars::Chart::wind;
    mars::drawPanel(buffer,frame->climate(),centerPoint(sample.display),selectedLayer,showChart?chart:mars::Chart::natural,sample.seconds,
                    soilView ? selectedDepth : -1,caveView ? inspected : cave,geologyView ? bedIndex : -1,
                    caveView ? selectedRoom : -1,planetView ? &statistics : nullptr);
    SetStretchBltMode(dc,HALFTONE);
    SetBrushOrgEx(dc,0,0,nullptr);
    StretchBlt(dc,0,0,client.right,client.bottom,buffer,0,0,mars::panelWidth,mars::panelHeight,SRCCOPY);
    SelectObject(buffer,previousBitmap);
    DeleteObject(imageBuffer);
    DeleteDC(buffer);
    EndPaint(w,&paintInfo);
    return 0;
}
void openPanel(HWND w,bool soil=false,bool geology=false,bool interior=false,bool global=false) {
    const bool closing=panel && IsWindowVisible(panel) && soilView==soil && geologyView==geology && caveView==interior && planetView==global;
    planetView=global;
    caveView=interior;
    geologyView=geology;
    soilView=soil;
    if(!panel) {
        RECT work{};
        SystemParametersInfoW(SPI_GETWORKAREA,0,&work,0);
        const double factor=mars::clamp(fmin((work.right-work.left-20.)/mars::panelWidth,
                                  (work.bottom-work.top-55.)/mars::panelHeight),.4,1.);
        const DWORD style=WS_OVERLAPPED|WS_CAPTION|WS_SYSMENU|WS_THICKFRAME;
        RECT size{0,0,LONG(mars::panelWidth*factor),LONG(mars::panelHeight*factor)};
        AdjustWindowRectEx(&size,style,FALSE,WS_EX_TOOLWINDOW);
        const int width=size.right-size.left;
        panel=CreateWindowExW(WS_EX_TOOLWINDOW,L"MarsStats",L"Состояние планеты",style,
                              work.right-width-8,work.top+8,width,size.bottom-size.top,
                              w,nullptr,GetModuleHandleW(nullptr),nullptr);
    }
    if(panel) {
        ShowWindow(panel,closing?SW_HIDE:SW_SHOWNOACTIVATE);
        if(!closing) InvalidateRect(panel,nullptr,FALSE);
    }
}

// Timing is part of the same immutable publication as the displayed world.
// Calendar progress is accumulated only for the currently owned candidate.
void describeTiming(wchar_t (&out)[220],const mars::StepTimes& t) {
    wchar_t devices[64]{};
    if(hybrid) swprintf_s(devices,L" · FP64 на устройстве ИК %llu, ветер %llu",
        (unsigned long long)t.opticsGPU,(unsigned long long)t.windGPU);
    swprintf_s(out,L"свет %.1f · колонки %.1f · ветер %.1f (%llu) · утечка %.1f · лёд %.1f · учёт %.1f мс%ls",
        t.light,t.columns,t.wind,(unsigned long long)t.transfers,t.escape,t.ice,t.history,devices);
}

void caption(HWND w) {
    wchar_t text[840]{};
    if(jump) {
        const auto report=sim->poll();
        swprintf_s(text,L"%ls   |   Расчёт атмосферы   %.0f %%   ·   Esc отменить переход",title,report.percent());
        if(diagnostics) {
            wchar_t phases[220]{};
            describeTiming(phases,report.timing);
            wcscat_s(text,L"   |   С начала перехода · ");
            wcscat_s(text,phases);
        }
        SetWindowTextW(w,text);
        return;
    }
    const auto now=GetTickCount64();
    const auto info=refreshFields();
    const auto status=notice && now<noticeEnd ? notice : info.paused ? L"Пауза" : L"";
    const auto field=cursor.field(orbit.enabled);
    wchar_t section[110]=L"Разрез";
    if(!orbit.enabled && field!=mars::probe::Field::none) {
        swprintf_s(section,L"Разрез · %ls · %ls",mars::probe::metrics[int(field)].name,
                   cursor.adaptive?L"авто":L"фикс.");
    }
    if(orbit.enabled && chart==mars::Chart::wind)
        swprintf_s(section,L"Ветер · слой %d / %d · 0 … %.0f м/с · лог.",selectedLayer+1,mars::layerCount,mars::windMax);
    const auto mode=orbit.enabled && orbit.target ? mars::moons[orbit.target-1].name :
                    orbit.enabled && chart==mars::Chart::natural && orbit.zoom<.55 ? L"Орбиты" :
                    chart==mars::Chart::wind ? section :
                    orbit.enabled ? (chart==mars::Chart::natural?L"Глобус":mars::legends[int(chart)]) : section;
    const mars::Sun sun(info.display);
    const auto p=centerPoint(info.display);
    const wchar_t* seasons[]={L"весна",L"лето",L"осень",L"зима"};
    int minutes=int(sun.hour(p.longitude())*60.)%1440;
    wchar_t geo[222]{};
    swprintf_s(geo,L"%ls  %.2f°%ls  %.2f°E   ·   %02d:%02d   ·   %ls  Ls %.1f°   ·   ×%d",
        mode,fabs(p.latitude()/mars::deg),p.z<0?L"S":L"N",p.longitude()/mars::deg,
        minutes/60,minutes%60,seasons[sun.season(p.latitude())],sun.ls/mars::deg,
        mars::World::strides[info.speed]*60);
    if(orbit.enabled && orbit.target) {
        const auto& body=mars::moons[orbit.target-1];
        const mars::Vec v=body.at(info.display);
        swprintf_s(geo,L"%ls   ·   от центра %.0f км   ·   период %.2f ч   ·   ×%d",body.name,
            sqrt(v.dot(v))*.001,body.period/3600.,mars::World::strides[info.speed]*60);
    }
    if(!orbit.enabled && camera.span<18000.) {
        const auto cut=mars::cavityAt(camera.x);
        if(cut.id>=0) {
            const auto& state=frame->climate().caves[cut.id];
            wchar_t cave[116]{};
            swprintf_s(cave,L"   ·   Пещера №%d   ·   дно %.1f м   ·   стенки %+.1f °C   ·   иней %.3g г/м²   V",
                       cut.id+1,cut.floor,state.meanWall(mars::cave::plans()[cut.id])-273.15,
                       1000.*state.ice()/mars::cave::plans()[cut.id].area);
            wcscat_s(geo,cave);
        }
    }
    if(!orbit.enabled && camera.span<250.) {
        for(const auto& pit:mars::activeSection.craters) {
            const double dx=remainder(camera.x-pit.x,mars::length);
            if(hypot(dx,pit.offset)>.5*pit.diameter) continue;
            wchar_t crater[56]{};
            swprintf_s(crater,L"   ·   Кратер Ø %.1f м",pit.diameter);
            wcscat_s(geo,crater);
            break;
        }
    }
    if(diagnostics) {
        const auto& active=gpu ? gpu->cache : cache;
        double percent=100.*double(active.hits)/double(active.hits+active.misses+1);
        wchar_t extra[120]{};
        if(!orbit.enabled) {
            const auto local=frame->climate().local(p,info.display);
            swprintf_s(extra,L"  %.1f K  LOD %ls  кэш %.0f%%",local.ground,reduced?L"−":L"1",percent);
        }
        wchar_t compute[64]=L"Физика CPU";
        if(hybrid) {
            using mars::co2::Status;
            if(info.status==Status::ready)
                swprintf_s(compute,L"Физика %ls %u/%u",co2Warp ? L"WARP" : L"GPU",info.accepted,info.active);
            else {
                const wchar_t* reason=info.status==Status::memory ? L"мало памяти" :
                    info.status==Status::shader ? L"ошибка шейдера" :
                    info.status==Status::device ? L"сбой устройства" :
                    info.status==Status::invalid ? L"ошибка результата" : L"GPU недоступен";
                swprintf_s(compute,L"Физика CPU (%ls)",reason);
            }
        }
        wchar_t phases[220]{};
        describeTiming(phases,info.timing);
        swprintf_s(text,L"%ls  %ls  |  %ls  %.0f FPS  %.1f ms  |  %ls  |  %ls %.2f ms  ·  %ls  |  %ls  |  Солнце %.1f°  %.0f W/m²%ls",
           title,status,gpu ? (warp ? L"D3D11 WARP" : L"D3D11") : L"CPU",fps,frameMs,
           compute,info.timing.steps>1 ? L"расчёт" : L"шаг",info.ms,phases,geo,
           asin(mars::clamp(p.dot(sun.dir),-1.,1.))/mars::deg,sun.flux,extra);
    } else swprintf_s(text,L"%ls  %ls   |   %ls   |   0 · статистика   O · орбиты   I · атмосфера   U · грунт   L · породы   F1 · помощь",title,status,geo);
    if(panel && IsWindowVisible(panel)) {
        wchar_t label[56]{};
        if(planetView) swprintf_s(label,L"   |   Статистика %d · %d · %d",statistics.tab+1,statistics.row+1,statistics.window+1);
        else if(caveView) swprintf_s(label,L"   |   Камера %d",selectedRoom+1);
        else if(geologyView) swprintf_s(label,L"   |   Пласт %d",bedIndex+1);
        else if(soilView) {
            wchar_t depth[32]{};
            mars::depthLabel(depth,selectedDepth);
            swprintf_s(label,L"   |   Глубина %ls",depth);
        } else swprintf_s(label,L"   |   Слой %d",selectedLayer+1);
        wcscat_s(text,label);
    }
    if(cursor.pin.valid()) wcscat_s(text,L"   |   Точка закреплена");
    SetWindowTextW(w,text);
}

void notify(HWND w,const wchar_t* message) {
    notice=message;
    noticeEnd=GetTickCount64()+2400;
    caption(w);
}
void initStorage() {
    wchar_t root[32768];
    const DWORD n=GetEnvironmentVariableW(L"LOCALAPPDATA",root,DWORD(std::size(root)));
    if(!n || n>=std::size(root)) return;
    auto folder=fs::path(root)/L"Terraformania";
    std::error_code ec;
    fs::create_directories(folder,ec);
    if(ec) return;
    slot=folder/L"world.mars";
    autosave=folder/L"auto.mars";
}
bool saveTo(const fs::path& path) {
    mars::Save state;
    sim->snapshot(state.world);
    state.meridian=mars::activeSection.longitude;
    state.camera=camera;
    state.orbit=orbit;
    state.mode=scaleMode;
    return mars::storage::write(path,state);
}
bool restore(const fs::path& path,int width,int h) {
    mars::Save state;
    if(path.empty() || !mars::storage::read(path,state)) return false;
    mars::selectSection(state.meridian);
    sim->restore(state.world);
    chart=mars::Chart::natural;
    cursor={};
    orbit=state.orbit;
    camera=state.camera;
    if(width>0 && h>0) camera.span=camera.boundedSpan(camera.span,width,h);
    targetSpan=camera.span;
    scaleMode=state.mode;
    return true;
}
void autosaveWorld() {
    if(!protectAuto && !autosave.empty()) saveTo(autosave);
}

void invalidate(HWND w) {
    dirty=true;
    InvalidateRect(w,nullptr,FALSE);
}
void timer(HWND w,bool enabled) {
    if(ticking==enabled) return;
    if(enabled) {
        updated=GetTickCount64();
        ticking=SetTimer(w,1,16,nullptr)!=0;
    } else {
        KillTimer(w,1);
        ticking=false;
    }
}
void switchView(HWND w,bool original=false) {
    const auto info=sim->sample();
    if(orbit.target) { orbit.target=0; orbit.zoom=1.; }
    if(original) {
        orbit.enabled=false;
        camera=mars::Camera{};
        mars::selectSection(-1.);
    } else {
        orbit.enabled=!orbit.enabled;
        if(orbit.enabled) {
            orbit.center(mars::Track(mars::activeSection.longitude).at(camera.x),info.display);
            orbit.zoom=1.;
        }
    }
    if(original) { chart=mars::Chart::natural; cursor.extra=mars::probe::Field::none; }
    if(orbit.enabled && cursor.extra!=mars::probe::Field::none) chart=mars::Chart::natural;
    targetSpan=camera.span;
    timer(w,false);
    notice=nullptr;
    caption(w);
    invalidate(w);
}
void openSection(HWND w,mars::Vec point,double span=180000.,double shift=0.) {
    const double lon=point.longitude();
    mars::selectSection(lon);
    camera=mars::Camera{};
    camera.x=mars::wrap(point.latitude()*mars::radius);
    camera.span=span;
    camera.shift=shift;
    orbit.enabled=true;
    switchView(w);
}
void spaceView(HWND w,int target) {
    chart=mars::Chart::natural;
    cursor.extra=mars::probe::Field::none;
    orbit.enabled=true;
    orbit.target=target;
    orbit.zoom=target ? 1. : mars::Orbit::overview;
    orbit.latitude=(target ? 17. : 48.)*mars::deg;
    const auto time=sim->sample().display;
    const mars::Sun sun(time);
    if(target) {
        const mars::MoonView view(orbit,sun,1,1);
        orbit.longitude=mars::positive(view.light.longitude()+53*mars::deg);
    } else orbit.longitude=mars::positive(sun.dir.longitude()+mars::spin(time)+49.*mars::deg);
    if(scaleMode==mars::ScaleMode::hidden) scaleMode=mars::ScaleMode::ruler;
    timer(w,false);
    notice=nullptr;
    caption(w);
    invalidate(w);
}
void showEvent(HWND w,int id) {
    const auto time=refreshFields().seconds;
    if(id<0) {
        const auto& log=frame->climate().history;
        if(log.impacts==log.start) { notify(w,L"Падений пока нет · B — к следующему"); return; }
        const mars::Impact hit(log.impacts-1);
        openSection(w,hit.site,hit.diameter*1.22,-.07);
        notify(w,L"Ударный кратер");
    } else {
        mars::Vec p{};
        if(!mars::Sky(mars::Sun(time)).footprint(id,p)) { notify(w,L"Прохождение не найдено"); return; }
        spaceView(w,0);
        orbit.center(p,time);
        orbit.zoom=mars::Orbit::maxZoom;
        caption(w);
    }
}
void startJump(HWND w,WPARAM key) {
    timer(w,false);
    if(dragging) ReleaseCapture();
    const int id=key=='Y' ? -2 : key=='E' ? (keys[VK_SHIFT] ? 1 : 0) : -1;
    using mars::Destination;
    const auto plan=sim->request(id==-2 ? Destination::season : id==-1 ? Destination::impact :
                                 id==0 ? Destination::phobos : Destination::deimos);
    if(!plan.goal) return;
    const double t=6.*plan.first;
    jump=std::make_unique<JumpView>(JumpView{id,orbit.facing(t)-mars::Sun(t).dir.longitude()});
    notice=nullptr;
    caption(w);
}
void stepJump(HWND w) {
    const auto plan=sim->poll();
    if(!plan.ready() || !sim->acceptJump()) { caption(w); return; }
    const int id=jump->event;
    if(id==-2 && orbit.enabled && !orbit.target) {
        const double t=6.*plan.goal;
        orbit.longitude=mars::positive(mars::Sun(t).dir.longitude()+jump->phase+mars::spin(t));
    }
    jump.reset();
    if(id!=-2) showEvent(w,id);
    caption(w);
    invalidate(w);
    if(panel && IsWindowVisible(panel)) InvalidateRect(panel,nullptr,FALSE);
}
void changeTime(HWND w,WPARAM key) {
    const auto info=sim->sample();
    int speed=key>='1' && key<='4'?int(key-'1'):info.speed;
    if(key=='Y') { startJump(w,key); return; }
    if(key=='T' || key=='.') sim->step(key=='T');
    else sim->speed(speed);
    caption(w);
    invalidate(w);
}
void turn(double dx,double dy) {
    orbit.longitude=mars::positive(orbit.longitude-dx);
    orbit.latitude=mars::clamp(orbit.latitude+dy,-mars::tau*.25,mars::tau*.25);
}
void advance(HWND w,int width,int h) {
    if(width<1 || h<1) { timer(w,false); return; }
    ULONGLONG now=GetTickCount64();
    double dt=mars::clamp((now-updated)*.001,.001,.04);
    updated=now;
    int x=(keys[VK_LEFT]||keys['A'])-(keys[VK_RIGHT]||keys['D']);
    int y=(keys[VK_UP]||keys['W'])-(keys[VK_DOWN]||keys['S']);
    int z=(keys[VK_OEM_MINUS]||keys[VK_SUBTRACT])-(keys[VK_OEM_PLUS]||keys[VK_ADD]);
    if(orbit.enabled) {
        const double rate=dt*(keys[VK_SHIFT]?2.1:.88)/fmax(.55,orbit.zoom);
        turn(x*rate,y*rate);
        orbit.magnify(exp(-dt*1.6*z));
        if(!x && !y && !z) timer(w,false);
        invalidate(w);
        return;
    }
    if(z) {
        focus=0;
        targetSpan=camera.boundedSpan(targetSpan*exp(dt*2.7*z),width,h);
    }
    const double speed=dt*h*(keys[VK_SHIFT]?2.1:.58);
    if(x||y) camera.pan(x*speed,y*speed,h);
    double diff=log(targetSpan/camera.span);
    if(fabs(diff)>0.00001) {
        const double fraction=fabs(diff)<.001?1.:1.-exp(-22*dt);
        camera.zoom(exp(diff*fraction),focus,width,h);
    } else {
        camera.span=targetSpan;
        if(!x && !y && !z) timer(w,false);
    }
    invalidate(w);
}
void paint(HWND w,int width,int rows) {
    PAINTSTRUCT ps{};
    HDC dc=BeginPaint(w,&ps);
    if(width>=2 && rows>0) {
        auto begin=std::chrono::steady_clock::now();
        const int dpi=GetDeviceCaps(dc,LOGPIXELSX);
        const double threshold=detail.threshold(dragging || ticking);
        reduced=threshold>1.1;
        const auto sample=refreshFields();
        shownTime=sample.display;
        const mars::Sun sun(shownTime);
        cursor.expanded=keys[VK_SHIFT];
        instruments.prepare(width,rows,frame->climate(),orbit,camera,sample.seconds,shownTime,threshold);
        const auto& ink=instruments.canvas;
        if(gpu && !(orbit.enabled ? gpu->globe(width,rows,orbit,shownTime,scaleMode,&ink) :
                   gpu->render(width,rows,camera,scaleMode,dpi,sun,threshold,&ink))) {
            gpu.reset();
            dirty=true;
            notify(w,L"Direct3D недоступен · CPU");
        }
        if(!gpu && image.resize(width,rows)) {
            if(dirty && orbit.enabled) {
                mars::drawGlobe(image,orbit,shownTime,scaleMode);
            } else if(dirty) {
                mars::drawLandscape(image,camera,&cache,threshold,&sun);
                ink.paint(image,ink.layer);
                mars::drawScale(image,camera,scaleMode,dpi);
            }
            if(dirty) ink.paint(image,ink.hud);
            BITMAPINFO b{};
            b.bmiHeader.biSize=sizeof(BITMAPINFOHEADER);
            b.bmiHeader.biWidth=width;
            b.bmiHeader.biHeight=-rows;
            b.bmiHeader.biPlanes=1;
            b.bmiHeader.biBitCount=32;
            b.bmiHeader.biCompression=BI_RGB;
            StretchDIBits(dc,0,0,width,rows,0,0,width,rows, image.pixels,&b,DIB_RGB_COLORS,SRCCOPY);
        }
        if(dirty) {
            ++frames;
            frameMs=std::chrono::duration<double,std::milli>(std::chrono::steady_clock::now()-begin).count();
            detail.record(frameMs);
            dirty=false;
        }
    }
    EndPaint(w,&ps);
}
LRESULT CALLBACK windowProc(HWND w,UINT msg,WPARAM key,LPARAM data) {
    RECT rect{};
    GetClientRect(w,&rect);
    const int width=rect.right,h=rect.bottom;
    if(jump) {
        if(msg==WM_TIMER && key==4) { stepJump(w); return 0; }
        if(msg==WM_KEYDOWN && key==VK_ESCAPE) {
            sim->cancelJump();
            jump.reset();
            caption(w);
            invalidate(w);
            return 0;
        }
        if(msg==WM_KEYDOWN || msg==WM_MOUSEWHEEL || msg==WM_LBUTTONDOWN || msg==WM_MOUSEMOVE) return 0;
    }
    switch(msg) {
        case WM_ERASEBKGND: return 1;
        case WM_PAINT: paint(w,width,h); return 0;
        case WM_SIZE:
            if(key==SIZE_MINIMIZED) timer(w,false);
            else if(width>0&&h>0) {
                camera.span=camera.boundedSpan(camera.span,width,h);
                targetSpan=camera.boundedSpan(targetSpan,width,h);
                invalidate(w);
            }
            return 0;
        case WM_GETMINMAXINFO: {
            auto* p=reinterpret_cast<MINMAXINFO*>(data);
            p->ptMinTrackSize={400,300};
            return 0;
        }
        case WM_RBUTTONDOWN:
            if(!orbit.target) {
                cursor.visible=true;
                cursor.togglePin(GET_X_LPARAM(data),GET_Y_LPARAM(data));
                invalidate(w);
                UpdateWindow(w);
                caption(w);
            }
            return 0;
        case WM_MOUSELEAVE:
            cursor.leave();
            invalidate(w);
            return 0;
        case WM_LBUTTONDOWN:
            cursor.leave();
            SetFocus(w);
            SetCapture(w);
            dragging=true; moved=false;
            pressed=previous=POINT{GET_X_LPARAM(data),GET_Y_LPARAM(data)};
            targetSpan=camera.span;
            return 0;
        case WM_MOUSEMOVE:
            if(!dragging && cursor.visible && !orbit.target) {
                if(cursor.x<0) {
                    TRACKMOUSEEVENT track{sizeof(TRACKMOUSEEVENT),TME_LEAVE,w,0};
                    TrackMouseEvent(&track);
                }
                cursor.x=GET_X_LPARAM(data); cursor.y=GET_Y_LPARAM(data);
                invalidate(w);
            }
            if(dragging && h>0) {
                POINT point={GET_X_LPARAM(data),GET_Y_LPARAM(data)};
                moved=moved || abs(point.x-pressed.x)>3 || abs(point.y-pressed.y)>3;
                if(orbit.enabled) {
                    const double r=.432*fmin(width,h)*fmax(.55,orbit.zoom);
                    if(r>0) turn((point.x-previous.x)/r,(point.y-previous.y)/r);
                } else camera.pan(point.x-previous.x,point.y-previous.y,h);
                previous=point;
                invalidate(w);
            }
            return 0;
        case WM_LBUTTONUP:
            if(dragging && !moved && orbit.enabled && !orbit.target && width>0 && h>0) {
                mars::Vec point{};
                const mars::GlobeView view(orbit,shownTime,width,h);
                const double x=GET_X_LPARAM(data)+.5,y=GET_Y_LPARAM(data)+.5;
                const int target=chart==mars::Chart::natural ?
                    mars::pickMoon(view,mars::Sky(mars::Sun(shownTime)),x,y) : 0;
                if(target) spaceView(w,target);
                else if(view.pick(x,y,point)) openSection(w,point);
            }
            if(dragging) ReleaseCapture();
            dragging=false;
            return 0;
        case WM_CAPTURECHANGED: dragging=false; invalidate(w); return 0;
        case WM_MOUSEWHEEL:
            if(width>0 && h>0) {
                POINT mousePoint={GET_X_LPARAM(data),GET_Y_LPARAM(data)};
                ScreenToClient(w,&mousePoint);
                focus=(mousePoint.x-width*.5)/h;
                double notches=double(GET_WHEEL_DELTA_WPARAM(key))/WHEEL_DELTA;
                if(orbit.enabled) {
                    orbit.magnify(pow(1.2,notches));
                    invalidate(w);
                    return 0;
                }
                targetSpan=camera.wheelTarget(targetSpan,notches,width,h);
                timer(w,true);
            }
            return 0;
        case WM_SYSKEYDOWN:
            if(key==VK_F10 && !(data&(1L<<29))) {
                SendMessageW(w,WM_KEYDOWN,key,data);
                return 0;
            }
            break;
        case WM_SYSKEYUP:
            if(key==VK_F10 && !(data&(1L<<29))) return 0;
            break;
        case WM_KEYDOWN:
            if(key=='O' || key=='P' || key=='E' || key=='B' || key=='J' || key==VK_OEM_PERIOD) {
                if(data & (1L<<30)) return 0;
                if(key=='O') spaceView(w,0);
                else if(key=='P') spaceView(w,orbit.target==1 ? 2 : 1);
                else if(key==VK_OEM_PERIOD) changeTime(w,'.');
                else if(key=='J') showEvent(w,-1);
                else startJump(w,key);
                if(panel && IsWindowVisible(panel)) InvalidateRect(panel,nullptr,FALSE);
                return 0;
            }
            if(key=='0') {
                if(data & (1L<<30)) return 0;
                openPanel(w,false,false,false,true);
                caption(w);
                return 0;
            }
            if(planetView && panel && IsWindowVisible(panel) && key>='7' && key<='9') {
                if(key=='9') { if(!(data & (1L<<30))) statistics.span(); }
                else statistics.select(key=='7'?-1:1);
                InvalidateRect(panel,nullptr,FALSE);
                caption(w);
                return 0;
            }
            if(key=='V') {
                if(data & (1L<<30)) return 0;
                if(!caveView || !panel || !IsWindowVisible(panel)) {
                    const int here=orbit.enabled ? -1 : mars::cavityAt(camera.x).id;
                    if(here>=0) inspected=here;
                    else {
                        const auto& geom=mars::caverns()[inspected];
                        openSection(w,geom.site,geom.span(),-.30);
                    }
                    selectedRoom=1;
                }
                openPanel(w,false,false,true);
                caption(w);
                return 0;
            }
            if(key=='C') {
                if(data & (1L<<30)) return 0;
                const int here=orbit.enabled ? -1 : mars::cavityAt(camera.x).id;
                const int id=here<0 ? 0 : (here+1)%mars::caveCount;
                inspected=id;
                const auto& cave=mars::caverns()[id];
                openSection(w,cave.site,cave.span(),-.30);
                if(panel && IsWindowVisible(panel)) InvalidateRect(panel,nullptr,FALSE);
                return 0;
            }
            if(key=='G') {
                if(data & (1L<<30)) return 0;
                const bool south=!orbit.enabled && centerPoint(shownTime).z>.93;
                if(south) openSection(w,mars::radial(mars::deg,-85.9*mars::deg),6400.,-.295);
                else openSection(w,mars::radial(357.82*mars::deg,81.01*mars::deg),2650.,-.295);
                if(panel && IsWindowVisible(panel)) InvalidateRect(panel,nullptr,FALSE);
                return 0;
            }
            if(key==VK_ESCAPE && panel && IsWindowVisible(panel)) {
                ShowWindow(panel,SW_HIDE);
                caption(w);
                return 0;
            }
            if(key=='R' && geologyView && panel && IsWindowVisible(panel)) {
                if(data & (1L<<30)) return 0;
                const int edge=std::min(bedIndex,mars::soil::beds-2);
                const auto result=sim->submit(mars::DriveCommand::at(centerPoint(shownTime),edge));
                if(!result.accepted) return 0;
                notify(w,result.enabled ? L"Смешивание включено" : L"Смешивание выключено");
                InvalidateRect(panel,nullptr,FALSE);
                return 0;
            }
            if(key=='I' || key=='U' || key=='L' || key==VK_PRIOR || key==VK_NEXT) {
                if(data & (1L<<30)) return 0;
                if(key=='I' || key=='U' || key=='L') openPanel(w,key=='U',key=='L');
                else {
                    if(!panel || !IsWindowVisible(panel)) openPanel(w);
                    if(planetView) statistics.turn(key==VK_NEXT?1:-1);
                    else if(caveView)
                        selectedRoom=(selectedRoom+(key==VK_NEXT?1:2))%3;
                    else if(geologyView)
                        bedIndex=std::clamp(bedIndex+(key==VK_NEXT?1:-1),0,mars::soil::beds-1);
                    else if(soilView)
                        selectedDepth=int(mars::clamp(selectedDepth+(key==VK_NEXT?1:-1),0.,mars::soil::n));
                    else {
                        selectedLayer=(selectedLayer+(key==VK_PRIOR?1:mars::layerCount-1))%mars::layerCount;
                        if(chart==mars::Chart::wind) invalidate(w);
                    }
                    if(panel) InvalidateRect(panel,nullptr,FALSE);
                }
                caption(w);
                return 0;
            }
            if(key==VK_F12 || key=='N' || key=='Q' || key=='Z' || key=='H' || key=='X' || key=='F') {
                if(data & (1L<<30)) return 0;
                if(key==VK_F12) {
                    cursor.visible=!cursor.visible;
                    cursor.leave();
                    if(!cursor.visible) cursor.pin={};
                    notify(w,cursor.visible?L"Курсор включён":L"Курсор скрыт");
                } else if(orbit.enabled) {
                    notify(w,L"Откройте разрез щелчком по Марсу");
                } else if(key=='N') {
                    chart=mars::Chart::natural;
                    cursor.cycle(keys[VK_SHIFT]?-1:1);
                } else if(key=='X') {
                    const int count=cursor.extra==mars::probe::Field::grain ? mars::soil::grains : mars::gasCount;
                    if(cursor.extra==mars::probe::Field::grain || cursor.extra==mars::probe::Field::gas)
                        cursor.species=(cursor.species+1)%count;
                    else notify(w,L"N · выберите долю газа или породы");
                } else if(key=='Q') cursor.adaptive=!cursor.adaptive;
                else if(key=='Z') cursor.opacity=(cursor.opacity+1)%3;
                else if(key=='H') {
                    cursor.lines=!cursor.lines;
                    notify(w,cursor.lines?L"Изолинии температуры и высоты":L"Изолинии скрыты");
                } else {
                    cursor.arrows=!cursor.arrows;
                    notify(w,cursor.arrows?L"Стрелки теплопереноса вглубь и вверх":L"Стрелки теплопереноса скрыты");
                }
                caption(w);
                invalidate(w);
                return 0;
            }
            if(key=='5' || key=='6' || key=='7' || key==VK_OEM_COMMA || key=='K' || key==VK_F2 || key==VK_F4 || key==VK_F6 || key==VK_F7 ||
               key==VK_F8 || key==VK_F10 || key==VK_F11) {
                if(data & (1L<<30)) return 0;
                cursor.extra=mars::probe::Field::none;
                if(orbit.enabled && (orbit.target || orbit.zoom<.55 || orbit.zoom>4.)) {
                    if(orbit.target) orbit.center(centerPoint(shownTime),shownTime);
                    orbit.target=0;
                    orbit.zoom=1.;
                }
                using mars::Chart;
                chart=key=='5' ? Chart::clouds : key=='6' ? Chart::balance :
                      (key=='7' || key==VK_OEM_COMMA) ? Chart::wind :
                      key=='K' ? Chart::buried : key==VK_F4 ? Chart::temperature : key==VK_F6 ? Chart::pressure :
                      key==VK_F7 ? Chart::humidity : key==VK_F8 ? Chart::soil :
                      key==VK_F10 ? Chart::water : key==VK_F11 ? Chart::dry : Chart::natural;
                refreshFields();
                if(panel && IsWindowVisible(panel)) InvalidateRect(panel,nullptr,FALSE);
                caption(w);
                invalidate(w);
                return 0;
            }
            if(key==VK_TAB || key==VK_HOME || key=='T' || key=='Y' || (key>='1' && key<='4') || key==VK_F1) {
                if(data & (1L<<30)) return 0;
                if(key==VK_F1) {
                    MessageBoxW(w,L"Tab    Глобус / разрез     ·     Home    Исходный профиль\n"
                        L"На глобусе щёлкните по месту, чтобы открыть его разрез.\n"
                        L"Мышь или стрелки    Перемещение     ·     Колесо    Масштаб\n"
                        L"M    Разметка     ·     F3    Показатели     ·     0    Статистика планеты\n"
                        L"Обмен CO₂, воды и тепла    --column-gpu для видеокарты, --column-warp для проверки.\n"
                        L"F3    Время этапов и число переносов ветра     ·     --column-bench    Сравнение CPU и GPU\n\n"
                        L"O    Орбиты и солнечный ветер     ·     P    Фобос / Деймос\n"
                        L"Щелчок по метке приближает спутник. F2 возвращает Марс.\n"
                        L"E    Прохождение Фобоса    ·    Shift+E    Деймоса\n"
                        L"B    Следующее падение    ·    J    Последний кратер\n"
                        L"E и B переводят время вперёд и включают паузу. Точка    +6 с\n\n"
                        L"Пробел    Пауза     ·     T    Вперёд на четверть сола\n"
                        L"Y    Следующий сезон    Esc    Отменить переход     ·     1–4    ×60 / ×600 / ×3600 / ×36000\n"
                        L"В заголовке показаны координаты центра, местное солнечное\n"
                        L"время, сезон в этом полушарии и солнечная долгота Ls.\n\n"
                        L"C    Следующая пещера    ·    Приближение к дну колесом\n"
                        L"0    Статистика    PgUp/PgDn    Вкладки    7/8    Показатель    9    Период\n"
                        L"V    Микроклимат пещеры     PgUp / PgDn    Зал и галереи\n"
                        L"G    Разрезы ледников на севере и юге, по очереди\n"
                        L"K    Подземный лёд     L    Породы     PgUp / PgDn    Пласт\n"
                        L"R    На панели L включить / выключить перемешивание соседних пластов\n"
                        L"U    Температура грунта до 500 м    PgUp / PgDn    Глубина\n"
                        L"I    Профиль атмосферы и полярные шапки    PgUp / PgDn    Слой\n"
                        L"F2    Рельеф     F4    Температура     F6    Давление\n"
                        L"F7    Влажность     F8    Связанная вода     F10 / F11    Лёд H₂O / CO₂\n"
                        L"5    Облака     6    Радиационный баланс     7 или запятая    Ветер\n"
                        L"I и PgUp / PgDn    Слой ветра на глобусе. В статистике 7 меняет показатель.\n\n"
                        L"Наведение    Измерить     Shift    Подробности     ПКМ    Закрепить / снять\n"
                        L"F12    Скрыть / вернуть курсор     Tab    Глобус / разрез с картой\n"
                        L"В разрезе    N / Shift+N    Поля, включая жидкую воду     X    Вещество\n"
                        L"Q    Автошкала     Z    Прозрачность     H    Изолинии     F    Поток тепла\n\n"
                        L"F5    Сохранить     ·     F9    Загрузить",title,MB_OK);
                } else if(key==VK_TAB || key==VK_HOME) switchView(w,key==VK_HOME);
                else changeTime(w,key);
                return 0;
            }
            if(key==VK_F3 || key==VK_F5 || key==VK_F9 || key==VK_SPACE) {
                if(data & (1L<<30)) return 0;
                if(key==VK_F3) {
                    diagnostics=!diagnostics;
                    caption(w);
                } else if(key==VK_F5) {
                    notify(w,saveTo(slot)?L"Сохранено":L"Ошибка записи");
                } else if(key==VK_F9) {
                    bool ok=restore(slot,width,h);
                    if(ok) invalidate(w);
                    notify(w,ok?L"Загружено":L"Сохранение отсутствует или повреждено");
                } else {
                    sim->togglePause();
                    invalidate(w);
                    notice=nullptr;
                    caption(w);
                }
            } else if(key=='M') {
                if(!(data & (1L<<30))) { // Ignore key repeat.
                    scaleMode=mars::nextScaleMode(scaleMode);
                    invalidate(w);
                }
            } else if(key<256) {keys[key]=true;timer(w,true);}
            return 0;
        case WM_KEYUP:
            if(key<256) keys[key]=false;
            if(key==VK_SHIFT) invalidate(w);
            return 0;
        case WM_KILLFOCUS:
            memset(keys,0,sizeof keys);
            timer(w,false);
            invalidate(w);
            if(dragging) ReleaseCapture();
            dragging=false;
            return 0;
        case WM_TIMER:
            if(key==1 && ticking) advance(w,width,h);
            if(key==2) {
                const auto now=GetTickCount64();
                fps=1000.*frames/fmax(1.,double(now-lastReport));
                frames=0;
                lastReport=now;
                caption(w);
                if(panel && IsWindowVisible(panel)) InvalidateRect(panel,nullptr,FALSE);
                if(now>=noticeEnd) notice=nullptr;
            }
            if(key==3) autosaveWorld();
            if(key==4 && !IsIconic(w)) {
                const auto info=sim->sample();
                if(!info.paused && (orbit.enabled || fabs(info.display-shownTime)>=6.)) invalidate(w);
            }
            return 0;
        case WM_ENDSESSION: if(key) autosaveWorld(); return 0;
        case WM_DESTROY:
            autosaveWorld();
            gpu.reset();
            PostQuitMessage(0);
            return 0;
    }
    return DefWindowProcW(w,msg,key,data);
}
}
int WINAPI WinMain(HINSTANCE instance,HINSTANCE,LPSTR options,int show) {
    SetProcessDPIAware();
    if(!mars::loadPlanet()) return 3;
    frame=std::make_unique<mars::Simulation::Frame>();
    orbit.enabled=true;
    bool cpuRender=false,co2Gpu=false,benchmark=false;
    std::istringstream args(options);
    for(std::string arg;args>>arg;) {
        if(arg=="--cpu") cpuRender=true;
        if(arg=="--warp") warp=true;
        if(arg=="--column-bench" || arg=="--co2-bench") benchmark=true;
        if(arg=="--column-gpu" || arg=="--co2-gpu") co2Gpu=true;
        if(arg=="--column-warp" || arg=="--co2-warp") co2Warp=true;
    }
    initStorage();
    if(benchmark) {
        if(slot.empty()) return 5;
        const auto path=slot.parent_path()/L"co2-benchmark.md";
        std::ofstream output(path);
        const bool ok=output && mars::co2::benchmark(output,co2Warp);
        output.close();
        const bool complete=ok && bool(output);
        MessageBoxW(nullptr,path.c_str(),complete ? L"Сравнение расчёта колонок завершено" : L"Не удалось сравнить расчёт колонок",
                    MB_OK|(complete ? MB_ICONINFORMATION : MB_ICONERROR));
        return complete ? 0 : 6;
    }
    if(co2Gpu || co2Warp)
        hybrid=std::make_unique<mars::Climate::Hybrid>(co2Device,co2Device.init(co2Warp));
    sim=std::make_unique<mars::Simulation>(hybrid.get());
    sim->speed(1);
    WNDCLASSW cls{};
    cls.hInstance=instance;
    cls.lpszClassName=L"MarsProfileWindow";
    cls.lpfnWndProc=windowProc;
    cls.hCursor=LoadCursorW(nullptr,MAKEINTRESOURCEW(32512));
    if(!RegisterClassW(&cls)) return 1;
    auto stats=cls;
    stats.lpszClassName=L"MarsStats";
    stats.lpfnWndProc=panelProc;
    if(!RegisterClassW(&stats)) return 4;
    RECT bounds{};
    SystemParametersInfoW(SPI_GETWORKAREA,0,&bounds,0);
    int w=(bounds.right-bounds.left)*9/10,h=(bounds.bottom-bounds.top)*9/10;
    HWND win=CreateWindowExW(0,cls.lpszClassName,title,
        WS_OVERLAPPEDWINDOW,(bounds.left+bounds.right-w)/2,(bounds.top+bounds.bottom-h)/2,
        w,h,nullptr,nullptr,instance,nullptr);
    if(!win)return 2;
    RECT client{};
    GetClientRect(win,&client);
    std::error_code ec;
    if(!autosave.empty() && fs::exists(autosave,ec) && !restore(autosave,client.right,client.bottom)) {
        protectAuto=true;
        notify(win,L"Автосохранение повреждено · F5 для отдельной записи");
    }
    if(!cpuRender) {
        gpu=std::make_unique<mars::DirectRenderer>();
        if(!gpu->init(win,warp ? D3D_DRIVER_TYPE_WARP : D3D_DRIVER_TYPE_HARDWARE)) gpu.reset();
    }
    lastReport=GetTickCount64();
    SetTimer(win,2,500,nullptr);
    SetTimer(win,3,60000,nullptr);
    SetTimer(win,4,33,nullptr);
    caption(win);
    ShowWindow(win,show);
    UpdateWindow(win);
    MSG msg{};
    while(GetMessageW(&msg,nullptr,0,0)>0) {
        TranslateMessage(&msg);
        DispatchMessageW(&msg);
    }
    sim.reset();
    return 0;
}
