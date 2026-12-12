@echo off
rem Pass 168, journal 229. Unused seed 1057, full length, integrity only. Never pooled.
setlocal
cd /d "%~dp0"
set PLANET_ROOT_TRACE=0
set PLANET_ARC_TRACE=1
set PLANET_SEEDS=
set NUMBA_NUM_THREADS=2
".venv\Scripts\python.exe" -u -m scripts.run_sweep --name precheck-arc168 --grid "arc_load_rule=reset,carry" --seeds 1057 --workers 2 --control arc_load_rule-reset
exit /b %ERRORLEVEL%
