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
constexpr wchar_t title[]=L"Марс · v0.5.0";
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
mars::ScaleMode scaleMode=mars::ScaleMode::ruler;
bool dirty=true, dragging=false, ticking=false;
bool keys[256]{};
POINT previous{};
double targetSpan = camera.span, focus=0;
ULONGLONG updated=0;

void caption(HWND w) {
    wchar_t text[384]{};
    const auto now=GetTickCount64();
    const auto info=sim->sample(camera.x);
    const auto status=notice && now<noticeEnd ? notice : info.paused ? L"Пауза" : L"";
    if(diagnostics) {
        const auto& active=gpu ? gpu->cache : cache;
        double percent=100.*double(active.hits)/double(active.hits+active.misses+1);
        swprintf_s(text,L"%ls  |  %ls  %.0f FPS  %.1f ms  |  LOD %ls  кэш %.0f%%  |  шаг %.2f ms  %.1f K  T+%.0f s  %ls",
           title,gpu ? (warp ? L"D3D11 WARP" : L"D3D11") : L"CPU",fps,frameMs,
           reduced?L"−":L"1",percent,info.ms,info.kelvin,info.seconds,status);
    } else swprintf_s(text,L"%ls%ls%ls",title,*status?L"  |  ":L"",status);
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
    state.mode=scaleMode;
    return mars::storage::write(path,state);
}
bool restore(const fs::path& path,int width,int h) {
    mars::Save state;
    if(path.empty() || !mars::storage::read(path,state)) return false;
    sim->restore(state.world);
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
void advance(HWND w,int width,int h) {
    if(width<1 || h<1) { timer(w,false); return; }
    ULONGLONG now=GetTickCount64();
    double dt=mars::clamp((now-updated)*.001,.001,.04);
    updated=now;
    int x=(keys[VK_LEFT]||keys['A'])-(keys[VK_RIGHT]||keys['D']);
    int y=(keys[VK_UP]||keys['W'])-(keys[VK_DOWN]||keys['S']);
    int z=(keys[VK_OEM_MINUS]||keys[VK_SUBTRACT])-(keys[VK_OEM_PLUS]||keys[VK_ADD]);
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
        if(gpu && !gpu->render(width,rows,camera,scaleMode,dpi,threshold)) {
            gpu.reset();
            dirty=true;
            notify(w,L"Direct3D недоступен · CPU");
        }
        if(!gpu && image.resize(width,rows)) {
            if(dirty) {
                mars::drawLandscape(image,camera,&cache,threshold);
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
            dragging=true;
            previous={GET_X_LPARAM(data),GET_Y_LPARAM(data)};
            targetSpan=camera.span;
            return 0;
        case WM_MOUSEMOVE:
            if(dragging && h>0) {
                POINT point={GET_X_LPARAM(data),GET_Y_LPARAM(data)};
                camera.pan(point.x-previous.x,point.y-previous.y,h);
                previous=point;
                invalidate(w);
            }
            return 0;
        case WM_LBUTTONUP:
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
                targetSpan=camera.wheelTarget(targetSpan,notches,width,h);
                timer(w,true);
            }
            return 0;
        case WM_KEYDOWN:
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
                    notice=nullptr;
                    caption(w);
                }
            } else if(key=='M') {
                if(!(data & (1L<<30))) { // Ignore key repeat.
                    scaleMode=mars::nextScaleMode(scaleMode);
                    invalidate(w);
                }
            } else if(key==VK_HOME) {
                camera=mars::Camera{};
                targetSpan=camera.span;
                invalidate(w);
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
                if(diagnostics || notice) caption(w);
                if(now>=noticeEnd) notice=nullptr;
            }
            if(key==3) autosaveWorld();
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
    sim=std::make_unique<mars::Simulation>();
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
