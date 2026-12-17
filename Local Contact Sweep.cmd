@echo off
rem Pass 243. Test solver integrity with local contacts. See journal 305.
rem Set the argument to a matching completed Contact Baseline Sweep defaults arm.
setlocal
cd /d "%~dp0"
set NUMBA_NUM_THREADS=2
set OPENBLAS_NUM_THREADS=1
set "REFERENCE=%~1"
if not defined REFERENCE set "REFERENCE=outputs\planet-calibration\sweep-20261216-231817\defaults"
.venv\Scripts\python.exe -u -m scripts.run_sweep --name local-contacts-243 --workers 8 --grid claim_rule=nearest,local --control claim_rule-nearest --identity "%REFERENCE%" --borrow-control
exit /b %errorlevel%
