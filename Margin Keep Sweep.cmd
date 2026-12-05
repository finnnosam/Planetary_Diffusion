@echo off
rem Margin Keep Sweep (5 Dec; journal 199, pass 142). Rule and prediction fixed 5 Dec in journal 199 before any run.
rem  Why: pass 141's claim_rule 'coverage' (ownership by cell coverage; removes the transform aliasing of pass 140)
rem   failed V3 on both seed sets. Pass 142 found the carrier: cont_subducted, -0.42 km3/yr against -0.01 under
rem   'nearest' (6 of 6 seeds). Traced on seed 1001: 86% is continental margin nodes (one-node peninsulas, staircase
rem   corners) in cells an advancing ocean covers more of; 'coverage' gave such a cell to the plate covering most of it
rem   without the overlap score (continent beats ocean), and the margin node was consumed as if subducted.
rem  The fix (composition._update_rasters; tests\test_ownership.py ragged margin): under 'coverage' a continental plate
rem   node is hidden only where the world over it is continental. No number. Fixtures identical to pass 141's (shear
rem   and co-rotation zero). Default path bit-identical (ident.py, n 48 seed 7 at threads 1 and 2; n 217 seed 9999 at 2).
rem  Arms: A claim_rule-nearest (borrowed from pass 139's references, --identity), B claim_rule-coverage (fixed).
rem  Two calls: development seeds 1001-1006 (read first), then confirmation seeds 2001-2006.
rem  Vetoes, each set: pytest; elevation gates +-300 m on 6 of 6; ledgers close (v3_split, v3_per_seed; the
rem   update-share clause); detached area <= 0.01; highest node <= 8,850 m or no higher than A's; basement check
rem   ocean_thin_net.py; no RuntimeWarning or nan in any run.log.
rem  Defect measure (entries.py): B's whole-run cont_subducted no larger in size than A's largest seed + 0.05 km3/yr,
rem   every seed, both sets.
rem  Adoption: B passes every veto and the defect measure on both sets -> PARAMS claim_rule 'coverage' (defect fix).
rem  Prediction (reported, not deciding; development window -40...0 Myr, raw, paired B - A): update share back in A's
rem   range; ledger holes and merge in A's range; one-node holes down by 10 or more, crossings down by 0.5 or more per
rem   Mkm^2; floor < 10 Myr share down; T4 within its spread; land within +-0.01.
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
%PY% -u -m scripts.run_sweep --name margin-keep --grid %GRID% --seeds 1001,1002,1003,1004,1005,1006 --workers 8 --control %A% --identity %CAL%\sweep-20261204-190046\%REF% --borrow-control || goto fail
call :latest
call :probes
set "SWDEV=%SW%"
:confirm
set PLANET_SEEDS=2001,2002,2003,2004,2005,2006
%PY% -u -m scripts.run_sweep --name margin-keep-confirm --tests tests\test_plates.py --grid %GRID% --seeds 2001,2002,2003,2004,2005,2006 --workers 8 --control %A% --identity %CAL%\sweep-20261204-202654\%REF% --borrow-control || goto fail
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
