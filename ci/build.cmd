@echo off
setlocal
cd /d "%~dp0.."
set "VSROOT="
for /f "usebackq tokens=*" %%i in (`"%ProgramFiles(x86)%\Microsoft Visual Studio\Installer\vswhere.exe" -latest -products * -requires Microsoft.VisualStudio.Component.VC.Tools.x86.x64 -property installationPath`) do set "VSROOT=%%i"
if not defined VSROOT (
    echo MSVC x64 build tools not found
    exit /b 1
)
call "%VSROOT%\VC\Auxiliary\Build\vcvars64.bat" || exit /b 1
if not exist build mkdir build
cd src || exit /b 1
rc /nologo /fo ..\build\atlas.res mars.rc || exit /b 1
cd ..
cd build || exit /b 1
set "FLAGS=/nologo /std:c++17 /utf-8 /O2 /MT /EHsc /W4"
set "GRAPHICS=d3d11.lib dxgi.lib d3dcompiler.lib"
cl %FLAGS% /c ..\src\planet_data.cpp ..\src\resources.cpp || exit /b 1
set "CORE=planet_data.obj resources.obj"
cl %FLAGS% ..\src\headless.cpp %CORE% atlas.res /Fe:headless.exe || exit /b 1
cl %FLAGS% /c ..\src\store.cpp ..\src\replace.cpp ..\src\codec.cpp ..\src\decode.cpp || exit /b 1
set "APP=%CORE% store.obj replace.obj codec.obj decode.obj"
cl %FLAGS% ..\src\main.cpp %APP% atlas.res user32.lib gdi32.lib %GRAPHICS% /link /SUBSYSTEM:WINDOWS /MACHINE:X64 /OUT:Mars.exe || exit /b 1
rem The tests use assert, including in optimized builds.
for %%t in (relief scale ground engine performance planet climate) do (
    cl %FLAGS% /UNDEBUG ..\tests\%%t.cpp %APP% atlas.res gdi32.lib %GRAPHICS% /Fe:%%t.exe || exit /b 1
)
cl %FLAGS% ..\ci\frames.cpp %CORE% atlas.res gdiplus.lib gdi32.lib user32.lib %GRAPHICS% /Fe:frames.exe || exit /b 1
