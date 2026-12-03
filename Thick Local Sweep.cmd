@echo off
rem Thick Local Sweep (29 Nov; journal 177, pass 124). Rule and prediction fixed 29 Nov in journal 177 before any run.
rem  Not run on 29 Nov: the pre-check on seed 1033 (sweep-20261129-094937) failed V3 on the arm (merge term; journal 177
rem   section 4). Pass 134 (journal 189): re-pre-checked on today's default (seed 1037, Thick Local Precheck.cmd); run as
rem   written if every veto passes there. Only the borrowed controls changed, to pass 132's references.
rem  Why: pass 123 (journal 175) put the model's own column law on Earth's columns: the Te 30 km plate keeps narrow
rem   thickened crust as height, so land heights spread 1,450 m (IQR) against 655 observed and 985 under local Airy.
rem  The arm (PARAMS thickening_local_isostasy; surface._elevation_with_sediment; tests\test_plates.py
rem   test_thickened_belt_stands_at_its_own_airy_level): the thickened part of continental crust and its densified root
rem   stand at their local Airy level, as thinned crust already does; sediment and ocean loads keep the plate. No number.
rem  Pre-checks (precheck-p124-thicklocal): the belt test; the default path identical to HEAD step by step (ident.py,
rem   n 48 seed 7 70 steps at threads 1 and 2; n 217 seed 9999 60 steps at 2); a full-length run on seed 1033 beside
rem   its control (sweep precheck-thicklocal).
rem  Arms:
rem   thickening_local_isostasy-False  control (today's PARAMS). Borrowed: development from sweep-20261202-180712,
rem                                    confirmation from sweep-20261202-183813 (their kernel_units-column arms), first
rem                                    seed re-run.
rem   thickening_local_isostasy-True   the arm
rem  Two calls: development seeds 1001-1006 (read first), then confirmation seeds 2001-2006 (decide the terrain claim).
rem  Vetoes on the arm, both seed sets: V1 pytest; V2' elevation gates +-300 m on 6 of 6 seeds; V3 ledgers close
rem   (v3_split closure <= 0.001 km3/yr; crust_budget residual the control's size by seed, or its update share inside
rem   the control seeds' range +- 2 sd); V4 detached area <= 0.01; V5 highest node <= 8,850 m or no higher than the
rem   control's; the basement check ocean_thin_net.py on every seed; no RuntimeWarning or nan in any run.log.
rem  Prediction (decides on 2001-2006; paired mean arm - control; window -40 ... 0 Myr, raw geography unless stated):
rem   P1 crossings per Mkm2 fall by >= 2; P2 one-cell islands fall by >= 20; P3 one-cell holes fall by >= 20;
rem   P4 land median above sea (three_factor 'none', 0 Myr) falls by >= 30 m. P5 (expected worse, not deciding): the
rem   top 1% of the surface on the datum (hyps, 0 Myr) and the highest node fall.
rem  Adoption: every veto on both sets and P1-P4 on 2001-2006 -> PARAMS (worse scores become the next problem; P5 and
rem   foreland lowlands named). Vetoes pass, a P line fails: not adopted for terrain, option stays built and off.
rem   A veto fails: control kept, the failing veto next.
rem  Scored, reported: geography both readings (window and endpoint), column_pair, level_split, three_factor,
rem   continent, hyps per arm; run time per arm.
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
set A=thickening_local_isostasy-False
set B=thickening_local_isostasy-True
if /i "%~1"=="confirm" goto confirm
%PY% -u -m scripts.run_sweep --name thick-local --grid thickening_local_isostasy=False,True --seeds 1001,1002,1003,1004,1005,1006 --workers 8 --control %A% --identity %CAL%\sweep-20261202-180712\%REF% --borrow-control || goto fail
call :latest
call :probes || goto fail
set "SWDEV=%SW%"
:confirm
set PLANET_SEEDS=2001,2002,2003,2004,2005,2006
%PY% -u -m scripts.run_sweep --name thick-local-confirm --tests tests\test_plates.py --grid thickening_local_isostasy=False,True --seeds 2001,2002,2003,2004,2005,2006 --workers 8 --control %A% --identity %CAL%\sweep-20261202-183813\%REF% --borrow-control || goto fail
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
