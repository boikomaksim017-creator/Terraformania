@echo off
setlocal
cd /d "%~dp0.." || exit /b 1
set "SCALE=%~1"
if not defined SCALE set "SCALE=2"
for %%s in (1 2 4 8) do if "%SCALE%"=="%%s" goto build
echo Usage: ci\grid.cmd [1^|2^|4^|8] [--column-all^|--column-gpu^|--column-cuda^|--column-warp^|--geometry^|--build-only] [--bench]
exit /b 2

:build
set /a "WIDTH=120*SCALE, HEIGHT=60*SCALE"
set "NAME=Mars-%WIDTH%x%HEIGHT%.exe"
set "OUT=build\grid-obj-%SCALE%"
if not exist "%OUT%" mkdir "%OUT%" || exit /b 1
set "CUDA_GRID="
if "%MARS_CUDA%"=="1" (
    if not defined MARS_CUDA_RES (
        python -I ci\compile_cuda.py || exit /b 1
    )
    set "CUDA_GRID=..\cuda.res"
)
cd src || exit /b 1
rc /nologo /fo ..\%OUT%\atlas.res mars.rc || exit /b 1
cd ..\%OUT% || exit /b 1
set "FLAGS=/nologo /std:c++17 /utf-8 /O2 /MT /EHsc /W4 /UNDEBUG /DMARS_GRID_SCALE=%SCALE%"
set "SIM=..\..\src\sim"
cl %FLAGS% /MP %SIM%\core\integration.cpp %SIM%\planet\planet_data.cpp ^
    %SIM%\step\initial.cpp %SIM%\step\column.cpp %SIM%\step\advance.cpp %SIM%\diagnostics\accounts.cpp ^
    ..\..\src\platform\resources.cpp ..\..\src\tools\grid.cpp atlas.res %CUDA_GRID% d3d11.lib dxgi.lib d3dcompiler.lib /Fe:..\%NAME% || exit /b 1
cd ..\.. || exit /b 1
if "%~2"=="--build-only" exit /b 0
if "%~2"=="" (
    build\%NAME% --cpu
) else (
    build\%NAME% %2 %3
)
exit /b %errorlevel%
