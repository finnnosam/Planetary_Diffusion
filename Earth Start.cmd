@echo off
rem Infer the initial crust from 250 Ma relief. Use --initial-only for a fast check.
rem --replay pairs free and prescribed rotations to 240 Ma. --independent restores the original free start.
rem Report height, fragmentation and motion separately. No production adoption from this run.
setlocal
cd /d "%~dp0"
set NUMBA_NUM_THREADS=2
".venv\Scripts\python.exe" -u -m scripts.earth_start %*
exit /b %errorlevel%
