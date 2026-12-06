@echo off
rem Therm Below Sweep (6 Dec; journal 214, pass 155). Rule, band and prediction fixed 6 Dec in journal 214 before any run.
rem  Why: Astra's review A3 (journal 213) and passes 136-139: thermal_water_rule 'whole' jumps 0.45 |dl| at the shore;
rem   'below' (built pass 137, off) water-loads only the part of the motion below the sea (continuous). Last not adopted
rem   on one seed's ledger update share (pass 139); the band is now read over three default control sets
rem   (passes 139, 149, 154; precheck-p155-below\v3_band.py).
rem  Arms:
rem   A thermal_water_rule-whole  control (today's PARAMS), borrowed from pass 154's references, first seed re-run.
rem   B thermal_water_rule-below  the continuous law
rem  Vetoes on B, both sets: pytest; gates +-300 m on 6 of 6; V3 (closure 0, pooled band); detached <= 0.01; highest
rem   node <= 8,850 m or no higher than A's; basement (ocean_thin_net.py); no RuntimeWarning or nan in any run.log.
rem  Adoption: a defect fix; B -> PARAMS thermal_water_rule 'below' if it passes every veto on both sets.
rem  Prediction (window, raw, paired mean, each set): holes <= -40; shore step <= -20 m; crossings -4..+1; islands
rem   0..+60; land +-0.015. Reported, not deciding.
cd /d "%~dp0"
set PY=".venv\Scripts\python.exe"
set CAL=outputs\planet-calibration
set NUMBA_NUM_THREADS=2
set P82=%CAL%\precheck-p82-stepback
set P94=%CAL%\precheck-p94-level
set P95=%CAL%\precheck-p95-v3
set P115=%CAL%\precheck-p115-basement
set P139=%CAL%\precheck-p139-dock
set P149=%CAL%\precheck-p149-first
set P150=%CAL%\precheck-p150-flux
set P155=%CAL%\precheck-p155-below
set REF=boundary_length-contour
set A=thermal_water_rule-whole
set B=thermal_water_rule-below
set GRID=thermal_water_rule=whole,below
if /i "%~1"=="confirm" goto confirm
set SEEDS=1001,1002,1003,1004,1005,1006
set R1=%CAL%\sweep-20261204-190046\reviews\v3_split.txt:dock_spread-area_thermal_water_rule-whole
set R2=%CAL%\sweep-20261205-200937\reviews\v3_split.txt:rift_table-first
set R3=%CAL%\sweep-20261205-214527\reviews\v3_split.txt:boundary_length-contour
%PY% -u -m scripts.run_sweep --name therm-below --grid %GRID% --seeds %SEEDS% --workers 8 --control %A% --identity %CAL%\sweep-20261205-214527\%REF% --borrow-control || goto fail
call :latest
call :probes || goto fail
set "SWDEV=%SW%"
:confirm
set SEEDS=2001,2002,2003,2004,2005,2006
set PLANET_SEEDS=%SEEDS%
set R1=%CAL%\sweep-20261204-202654\reviews\v3_split.txt:dock_spread-area_thermal_water_rule-whole
set R2=%CAL%\sweep-20261205-204025\reviews\v3_split.txt:rift_table-first
set R3=%CAL%\sweep-20261205-221525\reviews\v3_split.txt:boundary_length-contour
%PY% -u -m scripts.run_sweep --name therm-below-confirm --tests tests\test_plates.py --grid %GRID% --seeds %SEEDS% --workers 8 --control %A% --identity %CAL%\sweep-20261205-221525\%REF% --borrow-control || goto fail
call :latest
call :probes || goto fail
echo Done: development %SWDEV%, confirmation %SW%
pause
exit /b 0
:latest
for /f "delims=" %%d in ('dir /b /ad /o-n %CAL%\sweep-2026*') do (set "SW=%CAL%\%%d" & exit /b 0)
exit /b 0
:probes
echo Probes on %SW%
%PY% %P115%\ocean_thin_net.py "%SW%\%A%" "%SW%\%B%" > "%SW%\reviews\ocean_thin_net.txt" 2>&1 || exit /b 1
%PY% %P95%\v3_split.py "%SW%\%A%" "%SW%\%B%" > "%SW%\reviews\v3_split.txt" 2>&1 || exit /b 1
%PY% %P95%\v3_per_seed.py "%SW%\%A%" "%SW%\%B%" > "%SW%\reviews\v3_per_seed.txt" 2>&1 || exit /b 1
%PY% %P155%\v3_band.py "%SW%\reviews\v3_split.txt" %B% %R1% %R2% %R3% > "%SW%\reviews\v3_band.txt" 2>&1 || exit /b 1
%PY% %P139%\dock_stats.py "%SW%\%A%" "%SW%\%B%" > "%SW%\reviews\dock_stats.txt" 2>&1 || exit /b 1
%PY% %P149%\plates_read.py "%SW%\%A%" "%SW%\%B%" > "%SW%\reviews\plates_read.txt" 2>&1 || exit /b 1
for %%a in (A B) do call :perarm %%a || exit /b 1
exit /b 0
:perarm
call set "ARM=%%%1%%"
%PY% %P150%\flux.py "%SW%\%ARM%" %SEEDS% > "%SW%\reviews\flux_%1.txt" 2>&1 || exit /b 1
%PY% %P94%\level_split.py "%SW%\%ARM%" > "%SW%\reviews\level_split_%1.txt" 2>&1 || exit /b 1
%PY% %P82%\three_factor.py "%SW%\%ARM%" > "%SW%\reviews\three_factor_%1.txt" 2>&1 || exit /b 1
%PY% %P82%\hyps.py "%SW%\%ARM%" > "%SW%\reviews\hyps_%1.txt" 2>&1 || exit /b 1
exit /b 0
:fail
echo FAILED, see the messages above
pause
exit /b 1
