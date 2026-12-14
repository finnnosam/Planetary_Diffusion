@echo off
rem Pass 168. Build once, then use the latest verified six-world cache.
setlocal
cd /d "%~dp0"
set NUMBA_NUM_THREADS=2
set PY=".venv\Scripts\python.exe"
if /i "%~1"=="build" goto build
if "%~1"=="" goto example
%PY% -u -m scripts.preview_branch --cache latest %*
exit /b %errorlevel%
:example
%PY% -u -m scripts.preview_branch --cache latest --arm arc_load_rule=carry
exit /b %errorlevel%
:build
%PY% -u -m scripts.preview_branch --build outputs\planet-calibration\sweep-20261213-212058\residual_time-arc
exit /b %errorlevel%
