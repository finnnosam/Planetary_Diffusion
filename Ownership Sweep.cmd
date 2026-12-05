@echo off
rem Ownership Sweep (4 Dec; journal 198, pass 141). Rule and prediction fixed 4 Dec in journal 198 before any run.
rem  Why: nearest-node claims alias along any boundary with tangential slip (pass 140, journal 197: an oblique sliding
rem   boundary makes 0.16-0.21 Mkm^2 of age-zero crust per step at any slip; between continents, ocean and one-node
rem   holes; co-rotating plates consume a little). Codex finding 4.
rem  The fix (PARAMS claim_rule 'coverage'; composition._coverage_claims, _read_by_own; tests\test_ownership.py): each
rem   plate's mask smoothed once over the 3 x 3 node mean in its own frame and read at the cell's nine sample points;
rem   new crust only where more than half the cell is on no plate, contested only where more than half is under two,
rem   else the plate covering most of it owns it; a plate node is hidden only if its own plate's world nodes did not
rem   read it; plate nodes are added only over new crust. On the fixtures (precheck-p140-transform): shear and
rem   co-rotation create and consume nothing; opening rate 97-108% of analytic, a one-off lag of up to 2.3 steps (the
rem   10-step opening band fails at 1 cm/yr; swept anyway, a recorded departure: journal 198 section 3a).
rem   Default path bit-identical (ident.py, n 48 seed 7 at threads 1 and 2; n 217 seed 9999 at 2).
rem  Arms: A claim_rule-nearest (borrowed from pass 139's references, --identity), B claim_rule-coverage.
rem  Two calls: development seeds 1001-1006 (read first), then confirmation seeds 2001-2006 for the vetoes.
rem  Vetoes, each set: pytest; elevation gates +-300 m on 6 of 6; ledgers close (v3_split, v3_per_seed; the
rem   update-share clause); detached area <= 0.01; highest node <= 8,850 m or no higher than A's; basement check
rem   ocean_thin_net.py; no RuntimeWarning or nan in any run.log.
rem  Adoption: B passes every veto on both sets -> PARAMS claim_rule 'coverage' (defect fix; no terrain confirmation).
rem  Prediction (reported, not deciding; development window -40...0 Myr, raw, paired B - A): one-node holes down by 10 or
rem   more, crossings down by 0.5 or more per Mkm^2; floor < 10 Myr share down (young_floor.py); T4 within its spread;
rem   land within +-0.005.
cd /d "%~dp0"
set PY=".venv\Scripts\python.exe"
set CAL=outputs\planet-calibration
set NUMBA_NUM_THREADS=2
set P82=%CAL%\precheck-p82-stepback
set P94=%CAL%\precheck-p94-level
set P95=%CAL%\precheck-p95-v3
set P115=%CAL%\precheck-p115-basement
set P141=%CAL%\precheck-p141-coverage
set REF=dock_spread-area_thermal_water_rule-whole
set A=claim_rule-nearest
set B=claim_rule-coverage
set GRID=claim_rule=nearest,coverage
if /i "%~1"=="confirm" goto confirm
%PY% -u -m scripts.run_sweep --name ownership --grid %GRID% --seeds 1001,1002,1003,1004,1005,1006 --workers 8 --control %A% --identity %CAL%\sweep-20261204-190046\%REF% --borrow-control || goto fail
call :latest
call :probes
set "SWDEV=%SW%"
:confirm
set PLANET_SEEDS=2001,2002,2003,2004,2005,2006
%PY% -u -m scripts.run_sweep --name ownership-confirm --tests tests\test_plates.py --grid %GRID% --seeds 2001,2002,2003,2004,2005,2006 --workers 8 --control %A% --identity %CAL%\sweep-20261204-202654\%REF% --borrow-control || goto fail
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
