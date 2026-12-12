@echo off
rem Build the side-by-side offline atlas from the development snapshots and local Earth datasets.
setlocal
cd /d "%~dp0"
set NUMBA_NUM_THREADS=2
".venv\Scripts\python.exe" -u -m scripts.earth_history %*
exit /b %errorlevel%
