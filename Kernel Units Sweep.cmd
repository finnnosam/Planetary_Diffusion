@echo off
rem Kernel Units Sweep (2 Dec; journal 186, pass 132). Rule fixed 2 Dec in journal 186 before the runs.
rem  Why: the erosion kernels' surface change is booked as solid sediment, and their loose cover is a solid thickness
rem   used as a height. With sediment_compaction the column then moves by that solid's bulk height (up to 2.3x on thin
rem   continental cover): eroding nodes end lower and depositing nodes higher than the kernels set. Pass 131: this
rem   carries +1.61 of the low basins' digging (kernel's own pattern +1.44, between-step filling -2.03).
rem  The fix (PARAMS kernel_units 'column'; surface._erode_column, graph_landscape erode_and_deposit_column /
rem   diffuse_column / column_solid / column_bulk, shelf.shelf_step_column; tests\test_kernel_column.py): every
rem   surface process carries solid volume, its laws act on the bulk surface, each node's surface is reset to its
rem   column after every process. No number.
rem  Pre-checks: the tests; the default path identical to HEAD step by step (precheck-p132-column\ident); a
rem   full-length run on seed 1036 beside its control (sweep precheck-kernelunits).
rem  Arms:
rem   kernel_units-surface  control (today's PARAMS). Borrowed from the pass 126 references, first seed re-run.
rem   kernel_units-column   the arm
rem  Two calls: development seeds 1001-1006, then confirmation seeds 2001-2006 (a defect fix: no prediction; run so
rem   the new default has a confirmation reference). Read the development seeds first.
rem  Vetoes on the arm: V1 pytest; V2 elevation gates +-300 m on 6 of 6 seeds; V3 ledgers close (v3_split closure
rem   <= 0.001 km3/yr; crust_budget residual the control's size by seed); V4 detached area <= 0.01; V5 highest node
rem   <= 8,850 m or no higher than the control's; ocean_thin_net.py on every seed; no RuntimeWarning or nan in run.log.
rem  Adoption: every veto passes -> PARAMS. A veto fails: built and off, the failing veto next. Terrain scored, reported.
cd /d "%~dp0"
set PY=".venv\Scripts\python.exe"
set CAL=outputs\planet-calibration
set NUMBA_NUM_THREADS=2
set P82=%CAL%\precheck-p82-stepback
set P94=%CAL%\precheck-p94-level
set P95=%CAL%\precheck-p95-v3
set P114=%CAL%\precheck-p114-therm
set P115=%CAL%\precheck-p115-basement
set REF=isolated_hidden-keep
set A=kernel_units-surface
set B=kernel_units-column
%PY% -u -m scripts.run_sweep --name kernel-units --grid kernel_units=surface,column --seeds 1001,1002,1003,1004,1005,1006 --workers 8 --control %A% --identity %CAL%\sweep-20261129-132032\%REF% --borrow-control || goto fail
call :latest
call :probes || goto fail
set "SWDEV=%SW%"
set PLANET_SEEDS=2001,2002,2003,2004,2005,2006
%PY% -u -m scripts.run_sweep --name kernel-units-confirm --tests tests\test_kernel_column.py --grid kernel_units=surface,column --seeds 2001,2002,2003,2004,2005,2006 --workers 8 --control %A% --identity %CAL%\sweep-20261129-134835\%REF% --borrow-control || goto fail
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
