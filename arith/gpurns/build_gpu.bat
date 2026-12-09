@echo off
rem Build grns_gpu.exe on Windows with nvcc + MSVC + MPIR (yafu's mp_dir).
rem Run from an "x64 Native Tools Command Prompt" for a Visual Studio
rem version your CUDA toolkit supports.
rem   build_gpu.bat [sm] [mpir_dir] [prof]
rem   sm        compute capability without the dot: 75, 86 (default), 89, 120
rem   mpir_dir  folder with gmp.h and mpir.lib (default C:\deps\mpir\lib\x64\Release)
rem   prof      build grns_gpu_prof.exe instead, with the option-C phase timers
rem Extra nvcc flags (e.g. -Xptxas -v) can be passed in the NVXFLAGS variable.

setlocal
set SM=%1
if "%SM%"=="" set SM=86
set MP=%2
if "%MP%"=="" set MP=C:\deps\mpir\lib\x64\Release
set OUTEXE=grns_gpu.exe
set PROFDEF=
if /I "%3"=="prof" (
    set OUTEXE=grns_gpu_prof.exe
    set PROFDEF=-DGRNS_PROF=1
)

nvcc -O3 -arch=sm_%SM% -lineinfo %PROFDEF% %NVXFLAGS% -DGRNS_Y_MAXS=40 -I"%MP%" -o %OUTEXE% grns_gpu.cu grns_setup.c grns_edw.c "%MP%\mpir.lib"
if errorlevel 1 (
    echo build failed
    exit /b 1
)
echo built %OUTEXE% for sm_%SM%
endlocal
