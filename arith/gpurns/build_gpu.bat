@echo off
rem Build grns_gpu.exe on Windows with nvcc + MSVC + MPIR (yafu's mp_dir).
rem Run from an "x64 Native Tools Command Prompt" for a Visual Studio
rem version your CUDA toolkit supports.
rem   build_gpu.bat [sm] [mpir_dir]
rem   sm        compute capability without the dot: 75, 86 (default), 89, 120
rem   mpir_dir  folder with gmp.h and mpir.lib (default C:\deps\mpir\lib\x64\Release)

setlocal
set SM=%1
if "%SM%"=="" set SM=86
set MP=%2
if "%MP%"=="" set MP=C:\deps\mpir\lib\x64\Release

nvcc -O3 -arch=sm_%SM% -lineinfo -DGRNS_Y_MAXS=40 -I"%MP%" -o grns_gpu.exe grns_gpu.cu grns_setup.c grns_edw.c "%MP%\mpir.lib"
if errorlevel 1 (
    echo build failed
    exit /b 1
)
echo built grns_gpu.exe for sm_%SM%
endlocal
