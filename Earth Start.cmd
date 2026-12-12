@echo off
rem Compare one 250 Ma Earth start with PALEOMAP. Use --initial-only for a fast check.
rem Report height, fragmentation and motion separately. No production adoption from this run.
setlocal
cd /d "%~dp0"
set NUMBA_NUM_THREADS=2
".venv\Scripts\python.exe" -u -m scripts.earth_start %*
exit /b %errorlevel%
