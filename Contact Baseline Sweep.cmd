@echo off
rem Pass 243. Check the unmodified post-209 default on six full development histories.
rem Use CLAUDE.md integrity limits and the pass 243 journal. Do not borrow earlier controls.
setlocal
cd /d "%~dp0"
set NUMBA_NUM_THREADS=2
set OPENBLAS_NUM_THREADS=1
.venv\Scripts\python.exe -u -m scripts.run_sweep --name contact-baseline-243 --workers 6 --control defaults
exit /b %errorlevel%
