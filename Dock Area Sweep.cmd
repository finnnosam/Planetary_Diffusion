@echo off
rem Dock Area Sweep (4 Dec; journal 196, pass 139). Rule fixed 4 Dec in journal 196 before any run.
rem  Why: docked arc crust was booked on one or two nodes when a trench node's band was much smaller than the area that
rem   docked (pass 138, journal 195: +168 km in one step on a staircase trench; +29 km on the default; 'owner' routing
rem   funnelled three trench nodes onto a two-node band, +78 km; not adopted).
rem  The fix (PARAMS dock_spread 'area'; crust_kernels.spread_to_band_area; tests\test_dock_spread.py): crust docks with
rem   its own area (composition keeps dock_area_pending); a trench node whose Gaussian-weighted band is smaller than the
rem   area docked onto it takes in the trench nodes it meets walking over its plate's nodes (then across plates for a
rem   one-node speck) until it is not; spread conserved. No number. The first walk, along the trench only, failed
rem   on two replayed steps (77 and 102 km on one node); the plate walk gives 2.6 and 4.1 km (journal 196 section 3).
rem   Every run books dock_stats (largest single-node docking gain, node-steps over 10 and 20 km; output only).
rem   Default path bit-identical (ident.py, n 48 seed 7 at threads 1 and 2; n 217 seed 9999 at 2).
rem  Arms:
rem   A dock_spread-trench_thermal_water_rule-whole  control, run FRESH (to book dock_stats); --identity against pass
rem      132's references (kernel_units-column; every seed: shared values IDENTICAL, or the sweep is void)
rem   B dock_spread-area_thermal_water_rule-whole    the fix
rem   C dock_spread-area_thermal_water_rule-below    the fix with pass 137's continuous thermal water loading
rem  Two calls: development seeds 1001-1006 (read first), then confirmation seeds 2001-2006.
rem  Vetoes, each arm, both sets: pytest; elevation gates +-300 m on 6 of 6; ledgers close (v3_split, v3_per_seed);
rem   detached area <= 0.01; highest node <= 8,850 m or no higher than A's; basement check ocean_thin_net.py; no
rem   RuntimeWarning or nan in any run.log.
rem  Docking measures (dock_stats.py), each set: the arm's largest single-node docking gain over six seeds <= A's, and
rem   its node-steps over 20 km (sum) <= A's.
rem  Adoption: B passes every veto and both docking measures on both sets -> PARAMS dock_spread 'area'. If B is adopted
rem   and C passes the same on both sets, thermal_water_rule 'below' too. B fails: neither, the failing measure next.
rem   The adopted arm's runs are the new references.
rem  Reported, not deciding: geography of B and C against A, C against B; spikes.py census.
cd /d "%~dp0"
set PY=".venv\Scripts\python.exe"
set CAL=outputs\planet-calibration
set NUMBA_NUM_THREADS=2
set P82=%CAL%\precheck-p82-stepback
set P94=%CAL%\precheck-p94-level
set P95=%CAL%\precheck-p95-v3
set P114=%CAL%\precheck-p114-therm
set P115=%CAL%\precheck-p115-basement
set P138=%CAL%\precheck-p138-spike
set P139=%CAL%\precheck-p139-dock
set REF=kernel_units-column
set A=dock_spread-trench_thermal_water_rule-whole
set B=dock_spread-area_thermal_water_rule-whole
set C=dock_spread-area_thermal_water_rule-below
set GRID=dock_spread,thermal_water_rule=trench:whole,area:whole,area:below
if /i "%~1"=="confirm" goto confirm
%PY% -u -m scripts.run_sweep --name dock-area --grid %GRID% --seeds 1001,1002,1003,1004,1005,1006 --workers 8 --control %A% --identity %CAL%\sweep-20261202-180712\%REF% || goto fail
call :latest
call :probes || goto fail
set "SWDEV=%SW%"
:confirm
set PLANET_SEEDS=2001,2002,2003,2004,2005,2006
%PY% -u -m scripts.run_sweep --name dock-area-confirm --tests tests\test_plates.py --grid %GRID% --seeds 2001,2002,2003,2004,2005,2006 --workers 8 --control %A% --identity %CAL%\sweep-20261202-183813\%REF% || goto fail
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
%PY% %P139%\dock_stats.py "%SW%\%A%" "%SW%\%B%" "%SW%\%C%" > "%SW%\reviews\dock_stats.txt" 2>&1 || exit /b 1
%PY% %P115%\ocean_thin_net.py "%SW%\%A%" "%SW%\%B%" "%SW%\%C%" > "%SW%\reviews\ocean_thin_net.txt" 2>&1 || exit /b 1
%PY% %P95%\v3_split.py "%SW%\%A%" "%SW%\%B%" "%SW%\%C%" > "%SW%\reviews\v3_split.txt" 2>&1 || exit /b 1
%PY% %P95%\v3_per_seed.py "%SW%\%A%" "%SW%\%B%" "%SW%\%C%" > "%SW%\reviews\v3_per_seed.txt" 2>&1 || exit /b 1
%PY% %P138%\spikes.py "%SW%" > "%SW%\reviews\spikes.txt" 2>&1 || exit /b 1
for %%a in (A B C) do call :perarm %%a || exit /b 1
exit /b 0
:perarm
call set "ARM=%%%1%%"
%PY% %P94%\level_split.py "%SW%\%ARM%" > "%SW%\reviews\level_split_%1.txt" 2>&1 || exit /b 1
%PY% %P82%\three_factor.py "%SW%\%ARM%" > "%SW%\reviews\three_factor_%1.txt" 2>&1 || exit /b 1
%PY% %P82%\hyps.py "%SW%\%ARM%" > "%SW%\reviews\hyps_%1.txt" 2>&1 || exit /b 1
exit /b 0
:fail
echo FAILED, see the messages above
pause
exit /b 1
