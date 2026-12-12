@echo off
rem Full-resolution development endpoints of the displaced-water default (journal 227).
rem Compare a surface setting with or without one erosion step. No plate feedback.
rem With no arguments replay pass 164's shoreline comparison.
setlocal
cd /d "%~dp0"
set NUMBA_NUM_THREADS=2
set REF=outputs\planet-calibration\sweep-20261211-174751\water_load_rule-displaced
if "%~1"=="" goto example
".venv\Scripts\python.exe" -u -m scripts.preview_surface "%REF%" %*
exit /b %errorlevel%
:example
".venv\Scripts\python.exe" -u -m scripts.preview_surface "%REF%" --arm water_load_rule=column
exit /b %errorlevel%
