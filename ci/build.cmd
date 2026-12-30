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
if defined GITHUB_ACTIONS (
    python -I ci\check_structure.py || exit /b 1
)
if not exist build mkdir build
rem Compile once per full build. Do not link a stale CUDA resource by default.
set "MARS_CUDA_RES="
if "%MARS_CUDA%"=="1" (
    python -I ci\compile_cuda.py || exit /b 1
    set "MARS_CUDA_RES=cuda.res"
)
cd src || exit /b 1
rc /nologo /fo ..\build\atlas.res mars.rc || exit /b 1
cd ..
cd build || exit /b 1
set "FLAGS=/nologo /std:c++17 /utf-8 /O2 /MT /EHsc /W4"
set "GRAPHICS=d3d11.lib dxgi.lib d3dcompiler.lib"
rem Simulation, without Win32, UI, file storage or a graphics device.
cl %FLAGS% /MP /c ..\src\sim\core\integration.cpp ..\src\sim\planet\planet_data.cpp ..\src\sim\step\initial.cpp ..\src\sim\step\column.cpp ..\src\sim\step\advance.cpp ..\src\sim\diagnostics\accounts.cpp || exit /b 1
lib /nologo /out:simulation.lib integration.obj planet_data.obj initial.obj column.obj advance.obj accounts.obj || exit /b 1
cl %FLAGS% /c ..\src\platform\resources.cpp || exit /b 1
set "CORE=simulation.lib resources.obj atlas.res %MARS_CUDA_RES%"
cl %FLAGS% ..\src\tools\headless.cpp %CORE% /Fe:headless.exe || exit /b 1
cl %FLAGS% /MP /c ..\src\runtime\runner.cpp ..\src\storage\store.cpp ..\src\platform\replace.cpp ..\src\storage\codec.cpp ..\src\storage\decode.cpp || exit /b 1
set "APP=%CORE% runner.obj store.obj replace.obj codec.obj decode.obj"
cl %FLAGS% ..\src\app\win32\main.cpp %APP% user32.lib gdi32.lib %GRAPHICS% /link /SUBSYSTEM:WINDOWS /MACHINE:X64 /OUT:Mars.exe || exit /b 1
rem The tests use assert, including in optimized builds.
for %%t in (initialization session calendar hybrid reference compatibility relief scale ground engine performance planet climate solar) do (
    cl %FLAGS% /UNDEBUG ..\tests\%%t.cpp %APP% gdi32.lib user32.lib %GRAPHICS% /Fe:%%t.exe || exit /b 1
)
cl %FLAGS% ..\ci\frames.cpp %CORE% gdiplus.lib gdi32.lib user32.lib %GRAPHICS% /Fe:frames.exe || exit /b 1
rem Ready-to-run benchmark programs, including the native grid.
cl %FLAGS% ..\src\tools\grid_suite.cpp /Fe:Mars-Benchmark.exe || exit /b 1
cl %FLAGS% /UNDEBUG ..\src\tools\grid.cpp %CORE% %GRAPHICS% /Fe:Mars-120x60.exe || exit /b 1
cd ..
for %%s in (2 4 8) do (
    call ci\grid.cmd %%s --build-only || exit /b 1
)
if defined MARS_CUDA_RES (
    python -I ci\compile_cuda.py --verify || exit /b 1
)
