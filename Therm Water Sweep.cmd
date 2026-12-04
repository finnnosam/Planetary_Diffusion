@echo off
rem Therm Water Sweep (3 Dec; journal 194, pass 137). Rule and prediction fixed 3 Dec in journal 194 before any run.
rem  Why: pass 136 (journal 193, R3) found the surface solve water-loads C's thermal term as a whole where the dry
rem   result lies below the sea, a jump of 0.45 |dl| at the shore that carries most of the land and water one more
rem   solve flips. A defect of the law.
rem  The arm (PARAMS thermal_water_rule; lithosphere.water_loaded_term; surface.py; elevation_check reads the run's
rem   rule; tests\test_lithosphere.py test_thermal_water_below_is_continuous_and_old_away_from_the_sea): 'below'
rem   water-loads only the part of the term's motion below the sea (local isostasy with the water depth's own load).
rem   Equal to 'whole' wherever the column stays on one side of the sea. No number.
rem  Pre-checks (precheck-p137-thermwater): 'whole' bit-identical to HEAD step by step (ident.py, n 48 seed 7 70 steps
rem   at threads 1 and 2; n 217 seed 9999 60 steps at 2). No full-length pre-check: the rule keeps no state.
rem  Arms:
rem   thermal_water_rule-whole  control (today's PARAMS). Borrowed: development from sweep-20261202-180712,
rem                             confirmation from sweep-20261202-183813 (their kernel_units-column arms), first seed
rem                             re-run.
rem   thermal_water_rule-below  the arm
rem  Two calls: development seeds 1001-1006 (read first), then confirmation seeds 2001-2006.
rem  Vetoes on the arm, both seed sets: V1 pytest; V2' elevation gates +-300 m on 6 of 6 seeds; V3 ledgers close
rem   (v3_split, v3_per_seed); V4 detached area <= 0.01; V5 highest node <= 8,850 m or no higher than the control's;
rem   the basement check ocean_thin_net.py on every seed; no RuntimeWarning or nan in any run.log.
rem  Adoption: a defect fix: every veto on both sets -> PARAMS 'below', its runs the new references.
rem  Prediction (journal 194; paired arm - control, window -40 ... 0 Myr, raw geography; the terrain claim on
rem   2001-2006): P1 shore step falls >= 15 m; P2 one-cell islands fall >= 10%; P3 crossings per Mkm2 fall >= 1;
rem   P4 water 0-200 m deep holds or rises (>= -0.2 points); P5 land fraction +-0.01, land median (three_factor,
rem   0 Myr) +-40 m, low flat interior and far low land +-1.5 points; P6 flips.py (separate, seed 9999).
cd /d "%~dp0"
set PY=".venv\Scripts\python.exe"
set CAL=outputs\planet-calibration
set NUMBA_NUM_THREADS=2
set P82=%CAL%\precheck-p82-stepback
set P94=%CAL%\precheck-p94-level
set P95=%CAL%\precheck-p95-v3
set P114=%CAL%\precheck-p114-therm
set P115=%CAL%\precheck-p115-basement
set REF=kernel_units-column
set A=thermal_water_rule-whole
set B=thermal_water_rule-below
if /i "%~1"=="confirm" goto confirm
%PY% -u -m scripts.run_sweep --name therm-water --grid thermal_water_rule=whole,below --seeds 1001,1002,1003,1004,1005,1006 --workers 8 --control %A% --identity %CAL%\sweep-20261202-180712\%REF% --borrow-control || goto fail
call :latest
call :probes || goto fail
set "SWDEV=%SW%"
:confirm
set PLANET_SEEDS=2001,2002,2003,2004,2005,2006
%PY% -u -m scripts.run_sweep --name therm-water-confirm --tests tests\test_plates.py --grid thermal_water_rule=whole,below --seeds 2001,2002,2003,2004,2005,2006 --workers 8 --control %A% --identity %CAL%\sweep-20261202-183813\%REF% --borrow-control || goto fail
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
%PY% %P114%\column_pair.py "%SW%\%A%" "%SW%\%B%" > "%SW%\reviews\column_pair.txt" 2>&1 || exit /b 1
for %%a in (A B) do call :perarm %%a || exit /b 1
exit /b 0
:perarm
call set "ARM=%%%1%%"
%PY% %P94%\level_split.py "%SW%\%ARM%" > "%SW%\reviews\level_split_%1.txt" 2>&1 || exit /b 1
%PY% %P82%\three_factor.py "%SW%\%ARM%" > "%SW%\reviews\three_factor_%1.txt" 2>&1 || exit /b 1
%PY% %P82%\continent.py "%SW%\%ARM%" > "%SW%\reviews\continent_%1.txt" 2>&1 || exit /b 1
%PY% %P82%\hyps.py "%SW%\%ARM%" > "%SW%\reviews\hyps_%1.txt" 2>&1 || exit /b 1
exit /b 0
:fail
echo FAILED, see the messages above
pause
exit /b 1
