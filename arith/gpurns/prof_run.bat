@echo off
rem Windows version of prof_run.sh (see there and PROF_README.md).
rem Run from an "x64 Native Tools Command Prompt".
rem   prof_run.bat [sm] [mpir_dir]
rem Environment knobs: BANDS (default "512 1024 2048"), B1 (50000), NCU (ncu; "none" skips),
rem NCU_SET (full), SKIP (6), DEV (0).

setlocal enabledelayedexpansion
set SM=%1
if "%SM%"=="" set SM=86
set MP=%2
if "%MP%"=="" set MP=C:\deps\mpir\lib\x64\Release
if "%BANDS%"=="" set BANDS=512 1024 2048
if "%B1%"=="" set B1=50000
if "%NCU%"=="" set NCU=ncu
if "%NCU_SET%"=="" set NCU_SET=full
if "%SKIP%"=="" set SKIP=6
if "%DEV%"=="" set DEV=0

cd /d "%~dp0"
for /f %%i in ('powershell -NoProfile -Command "Get-Date -Format yyyyMMdd_HHmm"') do set TS=%%i
set OUT=prof_out_%COMPUTERNAME%_%TS%
mkdir %OUT%
set LOG=%OUT%\run_log.txt
echo start SM=%SM% BANDS=%BANDS% B1=%B1% DEV=%DEV% > %LOG%

(
  echo ### nvidia-smi & nvidia-smi
  echo ### clocks & nvidia-smi -q -d CLOCK,PERFORMANCE -i %DEV%
  echo ### nvcc & nvcc --version
  echo ### ncu & %NCU% --version
) > %OUT%\env.txt 2>&1

echo building grns_gpu.exe and grns_gpu_prof.exe (slow)
set NVXFLAGS=-Xptxas -v
call build_gpu.bat %SM% "%MP%" > %OUT%\build_gpu.txt 2>&1
call build_gpu.bat %SM% "%MP%" prof > %OUT%\build_gpu_prof.txt 2>&1
if not exist grns_gpu.exe (
  echo grns_gpu.exe did not build, see %OUT%\build_gpu.txt
  goto pack
)

cuobjdump -sass grns_gpu.exe > %OUT%\grns_gpu.sass 2>&1
cuobjdump -res-usage grns_gpu.exe > %OUT%\res_usage.txt 2>&1

for %%b in (%BANDS%) do (
  echo timing %%b
  grns_gpu.exe -d %DEV% prof %%b -b1 %B1% > %OUT%\time_%%b.txt 2>&1
  if exist grns_gpu_prof.exe grns_gpu_prof.exe -d %DEV% prof %%b -b1 %B1% > %OUT%\phase_%%b.txt 2>&1
)

if /I "%NCU%"=="none" goto pack
where %NCU% >nul 2>&1
if errorlevel 1 (
  echo ncu not found: skipped >> %LOG%
  goto pack
)
for %%b in (%BANDS%) do (
  echo ncu %%b
  %NCU% -f --kernel-name regex:k_edwc_chain --launch-skip %SKIP% --launch-count 1 --set %NCU_SET% --import-source yes -o %OUT%\ncu_%%b grns_gpu.exe -d %DEV% prof %%b -b1 %B1% > %OUT%\ncu_%%b.log 2>&1
  if exist %OUT%\ncu_%%b.ncu-rep (
    %NCU% -i %OUT%\ncu_%%b.ncu-rep --page details --csv > %OUT%\ncu_%%b_details.csv 2>>%LOG%
    %NCU% -i %OUT%\ncu_%%b.ncu-rep --page raw --csv > %OUT%\ncu_%%b_raw.csv 2>>%LOG%
    %NCU% -i %OUT%\ncu_%%b.ncu-rep --page details > %OUT%\ncu_%%b_details.txt 2>>%LOG%
    %NCU% -i %OUT%\ncu_%%b.ncu-rep --page source --csv --print-source sass > %OUT%\ncu_%%b_source_sass.csv 2>>%LOG%
  ) else (
    echo ncu produced no report for %%b, see ncu_%%b.log >> %LOG%
  )
)

:pack
tar -czf %OUT%.tar.gz %OUT%
echo send back: %CD%\%OUT%.tar.gz
endlocal
