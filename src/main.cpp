#define WIN32_LEAN_AND_MEAN
#define NOMINMAX
#include <windows.h>
#include <windowsx.h>
#include "scale.hpp"

namespace {
mars::Surface image;
mars::Camera camera;
mars::ScaleMode scaleMode=mars::ScaleMode::ruler;
bool dirty=true, dragging=false, ticking=false;
bool keys[256]{};
POINT previous{};
double targetSpan = camera.span, focus=0;
ULONGLONG updated=0;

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
        targetSpan=mars::clamp(targetSpan*exp(dt*2.7*z),100.,camera.maxSpan(width,h));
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
    if(width>0 && rows>0 && image.resize(width,rows)) {
        if(dirty) {
            image.draw(camera);
            mars::drawScale(image,camera,scaleMode,GetDeviceCaps(dc,LOGPIXELSX));
            dirty=false;
        }
        BITMAPINFO b{};
        b.bmiHeader.biSize=sizeof(BITMAPINFOHEADER);
        b.bmiHeader.biWidth=width;
        b.bmiHeader.biHeight=-rows;
        b.bmiHeader.biPlanes=1;
        b.bmiHeader.biBitCount=32;
        b.bmiHeader.biCompression=BI_RGB;
        StretchDIBits(dc,0,0,width,rows,0,0,width,rows,
                      image.pixels,&b,DIB_RGB_COLORS,SRCCOPY);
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
                double max=camera.maxSpan(width,h);
                camera.span=mars::clamp(camera.span,100.,max);
                targetSpan=mars::clamp(targetSpan,100.,max);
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
        case WM_CAPTURECHANGED: dragging=false; return 0;
        case WM_MOUSEWHEEL:
            if(width>0 && h>0) {
                POINT cursor={GET_X_LPARAM(data),GET_Y_LPARAM(data)};
                ScreenToClient(w,&cursor);
                focus=(cursor.x-width*.5)/h;
                double notches=double(GET_WHEEL_DELTA_WPARAM(key))/WHEEL_DELTA;
                targetSpan=mars::clamp(targetSpan*exp(-.47*notches),100.,camera.maxSpan(width,h));
                timer(w,true);
            }
            return 0;
        case WM_KEYDOWN:
            if(key=='M') {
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
            if(dragging) ReleaseCapture();
            dragging=false;
            return 0;
        case WM_TIMER:
            if(key==1) advance(w,width,h);
            return 0;
        case WM_DESTROY: PostQuitMessage(0); return 0;
    }
    return DefWindowProcW(w,msg,key,data);
}
}
int WINAPI WinMain(HINSTANCE instance,HINSTANCE,LPSTR,int show) {
    SetProcessDPIAware();
    WNDCLASSW cls{};
    cls.hInstance=instance;
    cls.lpszClassName=L"MarsProfileWindow";
    cls.lpfnWndProc=windowProc;
    cls.hCursor=LoadCursorW(nullptr,MAKEINTRESOURCEW(32512));
    if(!RegisterClassW(&cls)) return 1;
    RECT bounds{};
    SystemParametersInfoW(SPI_GETWORKAREA,0,&bounds,0);
    int w=(bounds.right-bounds.left)*9/10,h=(bounds.bottom-bounds.top)*9/10;
    HWND win=CreateWindowExW(0,cls.lpszClassName,L"\u041c\u0430\u0440\u0441",
        WS_OVERLAPPEDWINDOW,(bounds.left+bounds.right-w)/2,(bounds.top+bounds.bottom-h)/2,
        w,h,nullptr,nullptr,instance,nullptr);
    if(!win)return 2;
    ShowWindow(win,show);
    UpdateWindow(win);
    MSG msg{};
    while(GetMessageW(&msg,nullptr,0,0)>0) {
        TranslateMessage(&msg);
        DispatchMessageW(&msg);
    }
    return 0;
}
