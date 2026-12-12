@echo off
rem Run both Earth histories, or use --report with an existing output directory.
setlocal
cd /d "%~dp0"
set NUMBA_NUM_THREADS=2
".venv\Scripts\python.exe" -u -m scripts.earth_motion %*
exit /b %errorlevel%
