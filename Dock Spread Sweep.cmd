@echo off
rem Dock Spread Sweep (3 Dec; journal 195, pass 138). Rule fixed 3 Dec in journal 195 before any run.
rem  Why: pass 137's arm failed V5 on development seed 1006 (9,540 m): one node took +168 km of docked arc crust in
rem   one step. spread_to_band normalized the docked volume over its trench node's band, which on a staircase trench
rem   held only the node itself (d = 0, three sigma from the band's 150 km): the whole volume on one node.
rem  The fix (PARAMS dock_spread; crust_kernels.spread_to_band_owner; tests\test_dock_spread.py): 'owner' routes each
rem   docked volume to the nearest trench node of the plate that owns a band (as trench_flux 'consumed' routes the arc
rem   flux) and spreads it there, conserved. No number. Default path ('trench') bit-identical (ident.py, n 48 seed 7 at
rem   threads 1 and 2; n 217 seed 9999 at 2). No full-length pre-check: the rule keeps no state of its own.
rem  Arms:
rem   A dock_spread-trench_thermal_water_rule-whole  control (today's PARAMS). Borrowed: development from
rem      sweep-20261202-180712, confirmation from sweep-20261202-183813 (kernel_units-column), first seed re-run.
rem   B dock_spread-owner_thermal_water_rule-whole   the fix
rem   C dock_spread-owner_thermal_water_rule-below   the fix with pass 137's continuous thermal water loading
rem  Two calls: development seeds 1001-1006 (read first), then confirmation seeds 2001-2006.
rem  Vetoes, each arm, both sets: V1 pytest; V2' elevation gates +-300 m on 6 of 6; V3 ledgers close (v3_split,
rem   v3_per_seed); V4 detached area <= 0.01; V5 highest node <= 8,850 m or no higher than A's; the basement check
rem   ocean_thin_net.py; no RuntimeWarning or nan in any run.log.
rem  Adoption: B a defect fix: every veto on both sets -> PARAMS dock_spread 'owner'. If B is adopted and C passes
rem   every veto on both sets, thermal_water_rule 'below' too (terrain claim withdrawn, journal 194). B fails a veto:
rem   neither, the failing veto next. The adopted arm's runs are the new references.
rem  Reported, not deciding: spikes.py census per arm (expected to fall by half or more under B and C); geography of
rem   B and C against A, and C against B.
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
set REF=kernel_units-column
set A=dock_spread-trench_thermal_water_rule-whole
set B=dock_spread-owner_thermal_water_rule-whole
set C=dock_spread-owner_thermal_water_rule-below
set GRID=dock_spread,thermal_water_rule=trench:whole,owner:whole,owner:below
if /i "%~1"=="confirm" goto confirm
%PY% -u -m scripts.run_sweep --name dock-spread --grid %GRID% --seeds 1001,1002,1003,1004,1005,1006 --workers 8 --control %A% --identity %CAL%\sweep-20261202-180712\%REF% --borrow-control || goto fail
call :latest
call :probes || goto fail
set "SWDEV=%SW%"
:confirm
set PLANET_SEEDS=2001,2002,2003,2004,2005,2006
%PY% -u -m scripts.run_sweep --name dock-spread-confirm --tests tests\test_plates.py --grid %GRID% --seeds 2001,2002,2003,2004,2005,2006 --workers 8 --control %A% --identity %CAL%\sweep-20261202-183813\%REF% --borrow-control || goto fail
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
%PY% %P115%\ocean_thin_net.py "%SW%\%A%" "%SW%\%B%" "%SW%\%C%" > "%SW%\reviews\ocean_thin_net.txt" 2>&1 || exit /b 1
%PY% %P95%\v3_split.py "%SW%\%A%" "%SW%\%B%" "%SW%\%C%" > "%SW%\reviews\v3_split.txt" 2>&1 || exit /b 1
%PY% %P95%\v3_per_seed.py "%SW%\%A%" "%SW%\%B%" "%SW%\%C%" > "%SW%\reviews\v3_per_seed.txt" 2>&1 || exit /b 1
%PY% %P114%\column_pair.py "%SW%\%A%" "%SW%\%B%" > "%SW%\reviews\column_pair_B.txt" 2>&1 || exit /b 1
%PY% %P114%\column_pair.py "%SW%\%A%" "%SW%\%C%" > "%SW%\reviews\column_pair_C.txt" 2>&1 || exit /b 1
%PY% %P138%\spikes.py "%SW%" > "%SW%\reviews\spikes.txt" 2>&1 || exit /b 1
for %%a in (A B C) do call :perarm %%a || exit /b 1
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
