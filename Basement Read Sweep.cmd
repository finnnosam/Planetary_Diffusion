@echo off
rem Basement Read Sweep (5 Dec; journal 202, pass 145). Rule and prediction fixed 5 Dec in journal 202 before any run.
rem  Why: pass 143's 'coverage' (refills and merges conserve crust) passed every veto but the basement check on seed
rem   2006 (5.8 km3 "unbooked"). Pass 144: that thinning is booked erosion of normal oceanic crust under the sea (on
rem   unused seed 1043 it equals the unbooked part to the hundredth), which the veto did not read. The user's decision
rem   (5 Dec): the veto counts it as booked; re-sweep 'coverage' on both sets. Runs book it from pass 144 on.
rem  Arms: A claim_rule-nearest (borrowed from pass 139's references, --identity), B claim_rule-coverage.
rem  Two calls: development seeds 1001-1006 (read first), then confirmation seeds 2001-2006.
rem  Vetoes, each set: pytest; elevation gates +-300 m on 6 of 6; ledgers close (v3_split, v3_per_seed; the
rem   update-share clause as amended in pass 142); detached area <= 0.01; highest node <= 8,850 m or no higher than
rem   A's; basement check ocean_thin_net.py as corrected in pass 145; no RuntimeWarning or nan in any run.log.
rem  Defect measures (entries.py, whole run, every seed, both sets): B's cont_subducted, holes and merge each no larger
rem   in size than A's largest seed + 0.05 km3/yr.
rem  Adoption: B passes every veto and the defect measures on both sets -> PARAMS claim_rule 'coverage' (defect fix).
rem  Prediction (reported): B repeats pass 143's B bit for bit but the new ledger key (reviews\identity_B.txt against
rem   sweep-20261205-132826 / -140206); seed 2006's under-sea cut of normal crust >= 5.8 km3, so it passes.
cd /d "%~dp0"
set PY=".venv\Scripts\python.exe"
set CAL=outputs\planet-calibration
set NUMBA_NUM_THREADS=2
set P82=%CAL%\precheck-p82-stepback
set P94=%CAL%\precheck-p94-level
set P95=%CAL%\precheck-p95-v3
set P115=%CAL%\precheck-p115-basement
set P141=%CAL%\precheck-p141-coverage
set P142=%CAL%\precheck-p142-ledger
set REF=dock_spread-area_thermal_water_rule-whole
set A=claim_rule-nearest
set B=claim_rule-coverage
set GRID=claim_rule=nearest,coverage
if /i "%~1"=="confirm" goto confirm
%PY% -u -m scripts.run_sweep --name basement-read --grid %GRID% --seeds 1001,1002,1003,1004,1005,1006 --workers 8 --control %A% --identity %CAL%\sweep-20261204-190046\%REF% --borrow-control || goto fail
call :latest
set "OLDB=%CAL%\sweep-20261205-132826\%B%"
call :probes
set "SWDEV=%SW%"
:confirm
set PLANET_SEEDS=2001,2002,2003,2004,2005,2006
set "OLDB=%CAL%\sweep-20261205-140206\%B%"
%PY% -u -m scripts.run_sweep --name basement-read-confirm --tests tests\test_plates.py --grid %GRID% --seeds 2001,2002,2003,2004,2005,2006 --workers 8 --control %A% --identity %CAL%\sweep-20261204-202654\%REF% --borrow-control || goto fail
call :latest
call :probes
echo Done: development %SWDEV%, confirmation %SW%
pause
exit /b 0
:latest
for /f "delims=" %%d in ('dir /b /ad /o-n %CAL%\sweep-2026*') do (set "SW=%CAL%\%%d" & exit /b 0)
exit /b 0
:probes
rem each probe runs whatever the others do (pass 139: one crash stopped the confirmation call); read each output
echo Probes on %SW%
%PY% tools\compare_runs.py "%SW%\%B%" "%OLDB%" > "%SW%\reviews\identity_B.txt" 2>&1
%PY% %P142%\entries.py "%SW%\%A%" "%SW%\%B%" > "%SW%\reviews\entries.txt" 2>&1
%PY% %P141%\young_floor.py "%SW%\%A%" "%SW%\%B%" > "%SW%\reviews\young_floor.txt" 2>&1
%PY% %P115%\ocean_thin_net.py "%SW%\%A%" "%SW%\%B%" > "%SW%\reviews\ocean_thin_net.txt" 2>&1
%PY% %P95%\v3_split.py "%SW%\%A%" "%SW%\%B%" > "%SW%\reviews\v3_split.txt" 2>&1
%PY% %P95%\v3_per_seed.py "%SW%\%A%" "%SW%\%B%" > "%SW%\reviews\v3_per_seed.txt" 2>&1
for %%a in (A B) do call :perarm %%a
echo Probes done on %SW%
exit /b 0
:perarm
call set "ARM=%%%1%%"
%PY% %P94%\level_split.py "%SW%\%ARM%" > "%SW%\reviews\level_split_%1.txt" 2>&1
%PY% %P82%\three_factor.py "%SW%\%ARM%" > "%SW%\reviews\three_factor_%1.txt" 2>&1
%PY% %P82%\hyps.py "%SW%\%ARM%" > "%SW%\reviews\hyps_%1.txt" 2>&1
exit /b 0
:fail
echo FAILED, see the messages above
pause
exit /b 1
