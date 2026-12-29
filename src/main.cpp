#define WIN32_LEAN_AND_MEAN
#define NOMINMAX
#include <windows.h>
#include <windowsx.h>
#include <memory>
#include <string>
#include "d3d.hpp"
#include "save.hpp"

namespace {
namespace fs=std::filesystem;
constexpr wchar_t title[]=L"Марс · v0.6.0";
std::unique_ptr<mars::DirectRenderer> gpu;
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
POINT pressed{};
bool moved=false;
mars::ScaleMode scaleMode=mars::ScaleMode::ruler;
bool dirty=true, dragging=false, ticking=false;
bool keys[256]{};
POINT previous{};
double targetSpan = camera.span, focus=0;
ULONGLONG updated=0;

void caption(HWND w) {
    wchar_t text[512]{};
    const auto now=GetTickCount64();
    const auto info=sim->sample(camera.x);
    const auto status=notice && now<noticeEnd ? notice : info.paused ? L"Пауза" : L"";
    const auto mode=orbit.enabled ? L"Глобус" : L"Разрез";
    const mars::Sun sun(info.display);
    const auto p=orbit.enabled ? mars::radial(orbit.facing(info.display),orbit.latitude) :
                                mars::Track(mars::surveyLon).at(camera.x);
    const wchar_t* seasons[]={L"весна",L"лето",L"осень",L"зима"};
    int minutes=int(sun.hour(p.longitude())*60.)%1440;
    wchar_t geo[222]{};
    swprintf_s(geo,L"%ls  %.2f°%ls  %.2f°E   ·   %02d:%02d   ·   %ls  Ls %.1f°   ·   ×%d",
        mode,fabs(p.latitude()/mars::deg),p.z<0?L"S":L"N",p.longitude()/mars::deg,
        minutes/60,minutes%60,seasons[sun.season(p.latitude())],sun.ls/mars::deg,
        mars::World::strides[info.speed]*60);
    if(diagnostics) {
        const auto& active=gpu ? gpu->cache : cache;
        double percent=100.*double(active.hits)/double(active.hits+active.misses+1);
        wchar_t extra[120]{};
        if(!orbit.enabled) swprintf_s(extra,L"  %.1f K  LOD %ls  кэш %.0f%%",info.kelvin,reduced?L"−":L"1",percent);
        swprintf_s(text,L"%ls  %ls  |  %ls  %.0f FPS  %.1f ms  |  %ls  |  Солнце %.1f°  %.0f W/m²   шаг %.2f ms%ls",
           title,status,gpu ? (warp ? L"D3D11 WARP" : L"D3D11") : L"CPU",fps,frameMs,
           geo,asin(mars::clamp(p.dot(sun.dir),-1.,1.))/mars::deg,sun.flux,info.ms,extra);
    } else swprintf_s(text,L"%ls  %ls   |   %ls   |   F1 · управление",title,status,geo);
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
    state.camera=camera;
    state.orbit=orbit;
    state.mode=scaleMode;
    return mars::storage::write(path,state);
}
bool restore(const fs::path& path,int width,int h) {
    mars::Save state;
    if(path.empty() || !mars::storage::read(path,state)) return false;
    mars::atlas.select(state.world.meridian);
    sim->restore(state.world);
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
    const auto info=sim->sample(camera.x);
    if(original) {
        orbit.enabled=false;
        camera=mars::Camera{};
        mars::atlas.select(-1.);
        sim->configure(-1.,info.speed);
    } else {
        orbit.enabled=!orbit.enabled;
        if(orbit.enabled) {
            orbit.center(mars::Track(mars::surveyLon).at(camera.x),info.display);
            orbit.zoom=1.;
        }
    }
    targetSpan=camera.span;
    timer(w,false);
    notice=nullptr;
    caption(w);
    invalidate(w);
}
void openSection(HWND w,mars::Vec point) {
    const double lon=point.longitude();
    mars::atlas.select(lon);
    sim->configure(lon,sim->sample(camera.x).speed);
    camera=mars::Camera{};
    camera.x=mars::wrap(point.latitude()*mars::radius);
    camera.span=180000.;
    switchView(w);
}
void changeTime(HWND w,WPARAM key) {
    const auto info=sim->sample(camera.x);
    int speed=key>='1' && key<='4'?int(key-'1'):info.speed;
    const auto phase=orbit.facing(info.display)-mars::Sun(info.display).dir.longitude();
    sim->configure(mars::surveyLon,speed,char(key));
    if(key=='Y' && orbit.enabled) {
        // Keep the terminator in view when jumping by several months.
        const auto t=sim->sample(camera.x).display;
        orbit.longitude=mars::positive(mars::Sun(t).dir.longitude()+phase+mars::spin(t));
    }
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
        const double rate=dt*(keys[VK_SHIFT]?2.1:.88)/orbit.zoom;
        turn(x*rate,y*rate);
        orbit.zoom=mars::clamp(orbit.zoom*exp(-dt*1.6*z),.6,4.);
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
        shownTime=sim->sample(camera.x).display;
        const mars::Sun sun(shownTime);
        if(gpu && !(orbit.enabled ? gpu->globe(width,rows,orbit,shownTime) :
                   gpu->render(width,rows,camera,scaleMode,dpi,sun,threshold))) {
            gpu.reset();
            dirty=true;
            notify(w,L"Direct3D недоступен · CPU");
        }
        if(!gpu && image.resize(width,rows)) {
            if(dirty && orbit.enabled) {
                mars::drawGlobe(image,orbit,shownTime);
            } else if(dirty) {
                mars::drawLandscape(image,camera,&cache,threshold,&sun);
                mars::drawScale(image,camera,scaleMode,dpi);
            }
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
        case WM_LBUTTONDOWN:
            SetFocus(w);
            SetCapture(w);
            dragging=true; moved=false;
            pressed=previous=POINT{GET_X_LPARAM(data),GET_Y_LPARAM(data)};
            targetSpan=camera.span;
            return 0;
        case WM_MOUSEMOVE:
            if(dragging && h>0) {
                POINT point={GET_X_LPARAM(data),GET_Y_LPARAM(data)};
                moved=moved || abs(point.x-pressed.x)>3 || abs(point.y-pressed.y)>3;
                if(orbit.enabled) {
                    const double r=.432*fmin(width,h)*orbit.zoom;
                    if(r>0) turn((point.x-previous.x)/r,(point.y-previous.y)/r);
                } else camera.pan(point.x-previous.x,point.y-previous.y,h);
                previous=point;
                invalidate(w);
            }
            return 0;
        case WM_LBUTTONUP:
            if(dragging && !moved && orbit.enabled && width>0 && h>0) {
                mars::Vec point{};
                const mars::GlobeView view(orbit,shownTime,width,h);
                if(view.pick(GET_X_LPARAM(data)+.5,GET_Y_LPARAM(data)+.5,point)) openSection(w,point);
            }
            if(dragging) ReleaseCapture();
            dragging=false;
            return 0;
        case WM_CAPTURECHANGED: dragging=false; invalidate(w); return 0;
        case WM_MOUSEWHEEL:
            if(width>0 && h>0) {
                POINT cursor={GET_X_LPARAM(data),GET_Y_LPARAM(data)};
                ScreenToClient(w,&cursor);
                focus=(cursor.x-width*.5)/h;
                double notches=double(GET_WHEEL_DELTA_WPARAM(key))/WHEEL_DELTA;
                if(orbit.enabled) {
                    orbit.zoom=mars::clamp(orbit.zoom*pow(1.2,notches),.6,4.);
                    invalidate(w);
                    return 0;
                }
                targetSpan=camera.wheelTarget(targetSpan,notches,width,h);
                timer(w,true);
            }
            return 0;
        case WM_KEYDOWN:
            if(key==VK_TAB || key==VK_HOME || key=='T' || key=='Y' || (key>='1' && key<='4') || key==VK_F1) {
                if(data & (1L<<30)) return 0;
                if(key==VK_F1) {
                    MessageBoxW(w,L"Tab    Глобус / разрез     ·     Home    Исходный профиль\n"
                        L"На глобусе щёлкните по месту, чтобы открыть его разрез.\n"
                        L"Мышь или стрелки    Перемещение     ·     Колесо    Масштаб\n"
                        L"M    Разметка разреза     ·     F3    Показатели\n\n"
                        L"Пробел    Пауза     ·     T    Вперёд на четверть сола\n"
                        L"Y    Следующий сезон     ·     1–4    ×60 / ×600 / ×3600 / ×36000\n"
                        L"В заголовке показаны координаты центра, местное солнечное\n"
                        L"время, сезон в этом полушарии и солнечная долгота Ls.\n\n"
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
                if(now>=noticeEnd) notice=nullptr;
            }
            if(key==3) autosaveWorld();
            if(key==4 && !IsIconic(w)) {
                const auto info=sim->sample(camera.x);
                if(!info.paused && (orbit.enabled || fabs(info.display-shownTime)>=60.)) invalidate(w);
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
    if(!mars::atlas.load()) return 3;
    orbit.enabled=true;
    sim=std::make_unique<mars::Simulation>();
    sim->configure(-1.,1);
    initStorage();
    WNDCLASSW cls{};
    cls.hInstance=instance;
    cls.lpszClassName=L"MarsProfileWindow";
    cls.lpfnWndProc=windowProc;
    cls.hCursor=LoadCursorW(nullptr,MAKEINTRESOURCEW(32512));
    if(!RegisterClassW(&cls)) return 1;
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
    warp=strcmp(options,"--warp")==0;
    if(strcmp(options,"--cpu")!=0) {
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
