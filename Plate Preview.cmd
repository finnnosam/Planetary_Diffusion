@echo off
rem Development preview only. Journal 227 fixes the comparison before the runs.
rem No arguments compares the current model with pass 165 and the older water load at n=96.
rem Supply arguments to run a custom preview, e.g. --arm flow_slope=column --years 50
setlocal
cd /d "%~dp0"
set NUMBA_NUM_THREADS=2
if "%~1"=="" goto example
".venv\Scripts\python.exe" -u -m scripts.preview_plates %*
exit /b %errorlevel%
:example
".venv\Scripts\python.exe" -u -m scripts.preview_plates --arm flow_slope=column --arm water_load_rule=column
exit /b %errorlevel%
