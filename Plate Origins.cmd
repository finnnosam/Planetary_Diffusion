@echo off
rem Pass 170 diagnostics. Build a verified Branch Preview cache once first.
rem Continue six mature defaults, then run one Earth start and six velocity variants.
rem Creates a new folder and comparison atlas. Never changes production defaults.
setlocal
cd /d "%~dp0"
set NUMBA_NUM_THREADS=2
".venv\Scripts\python.exe" -u -m scripts.plate_origins all --workers 7 %*
exit /b %errorlevel%
