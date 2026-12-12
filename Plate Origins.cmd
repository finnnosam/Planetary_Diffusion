@echo off
rem Build a verified Branch Preview cache once first. Use --independent to reproduce pass 170.
rem Earth members share one crust inferred from 250 Ma PALEOMAP relief.
rem Continue six mature defaults, then run one Earth start and six velocity variants.
rem Creates a new folder and comparison atlas. Never changes production defaults.
setlocal
cd /d "%~dp0"
set NUMBA_NUM_THREADS=2
".venv\Scripts\python.exe" -u -m scripts.plate_origins all --workers 7 %*
exit /b %errorlevel%
