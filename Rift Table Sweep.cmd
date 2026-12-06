@echo off
rem Rift Table Sweep (5 Dec; journal 207, pass 149). Rule and prediction fixed 5 Dec in journal 207 section 4 before any run.
rem  Why: the ocean review (journal 206, O3) found the rifted-margin instrument reads margins again in later bins.
rem   Counted once (a node carried back 10 Myr with its plate that was not then beside floor <= 10 Myr old), Earth's
rem   production is 0.715 of the table split_rule 'earth' reads (pyGPlates TopologicalModel through Mueller et al.
rem   2019, all 9,140 observations traced), while the model's first readings are 1.03 x the margin its splits book:
rem   the rule books unique margin against a target that counts repeats.
rem  The option (breakup.EARTH_RIFT_PRODUCTION_FIRST; PARAMS rift_table; tests\test_breakup_match.py): 'first' reads
rem   Earth's first-reading table. No number added. Default path ('all') bit-identical (ident.py, n 48 seed 7 at threads
rem   1 and 2; n 217 seed 9999 at 2). No full-length pre-check: the option keeps no state.
rem  Arms:
rem   A rift_table-all    control (today's PARAMS). Borrowed: development from sweep-20261204-190046, confirmation
rem      from sweep-20261204-202654 (dock_spread-area_thermal_water_rule-whole), first seed re-run.
rem   B rift_table-first  Earth's margin counted once
rem  Two calls: development seeds 1001-1006 (read first), then confirmation seeds 2001-2006.
rem  Prediction, B against A paired (journal 207 4): (1) continental splits B/A 0.60-0.85; (2) rifted margin over the
rem   run per Mkm2 down 15-35%; (3) plates >= 1 Mkm2 at 0 Myr median down >= 2; (4) floor < 10 Myr at 0 Myr down >= 5%;
rem   (5) land >= 300 km from water up 0.5-4 points; (6) crossings per Mkm2 up by no more than 1; (7) land within
rem   +-1.5 points; (8) land concentration up (reported, a cost).
rem  Vetoes on B, both sets: V1 pytest; V2' elevation gates +-300 m on 6 of 6; V3 ledgers (v3_split, v3_per_seed);
rem   V4 detached area <= 0.01; V5 highest node <= 8,850 m or no higher than A's; the basement check ocean_thin_net.py;
rem   no RuntimeWarning or nan in any run.log.
rem  Adoption: a mismeasured input replaced by its measurement: B -> PARAMS rift_table 'first' if it passes every veto
rem   on both sets. Lines 1-3 (development) say whether the mechanism did what the measurement says; a terrain claim
rem   only if 5-7 hold on 2001-2006. The adopted arm's runs are the new references.
cd /d "%~dp0"
set PY=".venv\Scripts\python.exe"
set CAL=outputs\planet-calibration
set NUMBA_NUM_THREADS=2
set P82=%CAL%\precheck-p82-stepback
set P94=%CAL%\precheck-p94-level
set P95=%CAL%\precheck-p95-v3
set P115=%CAL%\precheck-p115-basement
set P149=%CAL%\precheck-p149-first
set REF=dock_spread-area_thermal_water_rule-whole
set A=rift_table-all
set B=rift_table-first
set GRID=rift_table=all,first
if /i "%~1"=="confirm" goto confirm
%PY% -u -m scripts.run_sweep --name rift-table --grid %GRID% --seeds 1001,1002,1003,1004,1005,1006 --workers 8 --control %A% --identity %CAL%\sweep-20261204-190046\%REF% --borrow-control || goto fail
call :latest
call :probes || goto fail
set "SWDEV=%SW%"
:confirm
set PLANET_SEEDS=2001,2002,2003,2004,2005,2006
%PY% -u -m scripts.run_sweep --name rift-table-confirm --tests tests\test_plates.py --grid %GRID% --seeds 2001,2002,2003,2004,2005,2006 --workers 8 --control %A% --identity %CAL%\sweep-20261204-202654\%REF% --borrow-control || goto fail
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
%PY% %P149%\plates_read.py "%SW%\%A%" "%SW%\%B%" > "%SW%\reviews\plates_read.txt" 2>&1 || exit /b 1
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
