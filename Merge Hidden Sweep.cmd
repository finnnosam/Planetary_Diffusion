@echo off
rem Merge Hidden Sweep (29 Nov; journal 178, pass 125). Rule fixed 29 Nov in journal 178 before the runs.
rem  Why: the crust ledger's 'merge' entry (-0.03 ... -0.21 km3/yr on 1001-1006, every control seed) is the merging
rem   small plate's continental crust hidden under another plate, deleted with the small plate (101-118% of the loss;
rem   eight observed replays identical to their sweeps; precheck-p125-merge/read_merge.txt). Pass 124's V3 failure was it.
rem  The fix (PARAMS merge_hidden 'stack'; events._carry_hidden; tests\test_plates.py test_merge_stacks_hidden_crust):
rem   that crust goes into the owning plate's raster at its world position (stacks on continental crust, takes oceanic
rem   or empty nodes, as _weld; area-scaled). No number.
rem  Pre-checks: the test; the default path identical to HEAD step by step (precheck-p125-merge/ident).
rem  Arms:
rem   merge_hidden-drop   control (today's PARAMS). Borrowed from sweep-20261128-125543 (therm_read-nearest), first
rem                       seed re-run.
rem   merge_hidden-stack  the arm
rem  One call: development seeds 1001-1006. A defect fix: no confirmation-seed prediction.
rem  Vetoes on the arm: V1 pytest; V2' elevation gates +-300 m on 6 of 6 seeds; V3 ledgers close (v3_split closure
rem   <= 0.001 km3/yr; crust_budget residual the control's size by seed, or its update share inside the control seeds'
rem   range +- 2 sd; the merge entry expected near zero); V4 detached area <= 0.01; V5 highest node <= 8,850 m or no
rem   higher than the control's; ocean_thin_net.py on every seed; no RuntimeWarning or nan in any run.log.
rem  Adoption: every veto passes -> PARAMS. A veto fails: control kept, the failing veto next. Terrain scored, reported.
cd /d "%~dp0"
set PY=".venv\Scripts\python.exe"
set CAL=outputs\planet-calibration
set NUMBA_NUM_THREADS=2
set P82=%CAL%\precheck-p82-stepback
set P94=%CAL%\precheck-p94-level
set P95=%CAL%\precheck-p95-v3
set P114=%CAL%\precheck-p114-therm
set P115=%CAL%\precheck-p115-basement
set REF=therm_read-nearest
set A=merge_hidden-drop
set B=merge_hidden-stack
%PY% -u -m scripts.run_sweep --name merge-hidden --grid merge_hidden=drop,stack --seeds 1001,1002,1003,1004,1005,1006 --workers 8 --control %A% --identity %CAL%\sweep-20261128-125543\%REF% --borrow-control || goto fail
for /f "delims=" %%d in ('dir /b /ad /o-n %CAL%\sweep-2026*') do (set "SW=%CAL%\%%d" & goto found)
:found
echo Probes on %SW%
%PY% %P115%\ocean_thin_net.py "%SW%\%A%" "%SW%\%B%" > "%SW%\reviews\ocean_thin_net.txt" 2>&1 || goto fail
%PY% %P95%\v3_split.py "%SW%\%A%" "%SW%\%B%" > "%SW%\reviews\v3_split.txt" 2>&1 || goto fail
%PY% %P95%\v3_per_seed.py "%SW%\%A%" "%SW%\%B%" > "%SW%\reviews\v3_per_seed.txt" 2>&1 || goto fail
%PY% %P114%\column_pair.py "%SW%\%A%" "%SW%\%B%" > "%SW%\reviews\column_pair.txt" 2>&1 || goto fail
for %%a in (A B) do call :perarm %%a || goto fail
echo Done: %SW%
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
exit /b 1
