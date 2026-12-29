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
cd build || exit /b 1
set "FLAGS=/nologo /std:c++17 /utf-8 /O2 /MT /EHsc /W4"
cl %FLAGS% ..\src\main.cpp user32.lib gdi32.lib /link /SUBSYSTEM:WINDOWS /MACHINE:X64 /OUT:Mars.exe || exit /b 1
rem The tests use assert, including in optimized builds.
for %%t in (relief scale ground) do (
    cl %FLAGS% /UNDEBUG ..\tests\%%t.cpp /Fe:%%t.exe || exit /b 1
)
cl %FLAGS% ..\ci\frames.cpp gdiplus.lib /Fe:frames.exe || exit /b 1
