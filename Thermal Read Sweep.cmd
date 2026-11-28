@echo off
rem Thermal Read Sweep (28 Nov; journal 159, pass 114). Rule fixed 28 Nov before the runs.
rem  Why: pass 113 (journal 158) found C's lower continental level in its lithosphere term (0.85 of -190 m on crust
rem   >= 30 km) and that term's excess in the overlap's write-back: each world node whose thermal age changes writes its
rem   nine-point mean age back to its nearest plate node, +60.8 km of continental mean L over 250 Myr (6 of 6 seeds).
rem  The arm (built this pass; PARAMS therm_read; composition._tent_gather; tests\test_therm_read.py): under 'overlap'
rem   the thermal age is read at the nearest plate node, as the crust type and orogeny age already are, so mixing is
rem   zero by construction; thickness, sediment, rock and formation age keep the overlap. No number added.
rem  Pre-checks (precheck-p114-therm): the three unit tests pass (nearest read exact, the other fields unchanged, a
rem   write-back with no event leaves every age under 'nearest' and moves them under 'remap'); the default path is
rem   identical step by step to the speed baseline (n 48 seed 7 70 steps at threads 1 and 2; n 217 seed 9999 60 steps at 2).
rem  Arms:
rem   therm_read-remap    control (today's PARAMS, C). Borrowed: development from sweep-20261127-192554, confirmation
rem                       from sweep-20261127-195437 (their remap_rule-overlap_rift_area-plates arms), first seed re-run.
rem   therm_read-nearest  the arm
rem  Two calls: development seeds 1001-1006 (read first), then confirmation seeds 2001-2006, whose prediction is frozen
rem   in precheck-p114-therm\prediction.md (written before this sweep; decides on 2001-2006 only).
rem  Rule. Vetoes on the arm, both seed sets: V1 pytest; V2' elevation gates +-300 m on 6 of 6 seeds; V3 ledgers close
rem   (v3_split closure <= 0.001 km3/yr; crust_budget residual the control's size by seed, or its update share inside
rem   the control seeds' range +- 2 sd); V4 detached area <= 0.01; V5 highest node <= 8,850 m or no higher than the
rem   control's; no oceanic node below 6,999 m in any snapshot (ocean_thin.py); no RuntimeWarning or nan in any run.log.
rem  Adoption: a defect fix. The arm becomes PARAMS if it passes every veto on both seed sets; fails one: the control
rem   kept, the failing veto next. The terrain claim only if the frozen prediction holds on 2001-2006 (six deciding
rem   lines); a failed line is reported and read next. Measures the prediction expects to worsen (far low land, shore
rem   step) become the next problem if adopted.
rem  First launch (28 Nov 12:55): the development call ran (sweep-20261128-125543); :latest then picked
rem   sweep-speed-pass3 (name order), so the probes and the confirmation call did not run. :latest now matches
rem   sweep-2026* only; the development probes were run by hand and the rest by this file with the argument confirm.
rem  Scored, reported: geography (window and endpoint), column_pair (the column by term, L), level_split, three_factor,
rem   continent, hyps per arm; run time per arm.
cd /d "%~dp0"
set PY=".venv\Scripts\python.exe"
set CAL=outputs\planet-calibration
set NUMBA_NUM_THREADS=2
set P82=%CAL%\precheck-p82-stepback
set P94=%CAL%\precheck-p94-level
set P95=%CAL%\precheck-p95-v3
set P112=%CAL%\precheck-p112-transfer
set P114=%CAL%\precheck-p114-therm
set REF=remap_rule-overlap_rift_area-plates
set A=therm_read-remap
set B=therm_read-nearest
if /i "%~1"=="confirm" goto confirm
%PY% -u -m scripts.run_sweep --name therm-read --grid therm_read=remap,nearest --seeds 1001,1002,1003,1004,1005,1006 --workers 8 --control %A% --identity %CAL%\sweep-20261127-192554\%REF% --borrow-control || goto fail
call :latest
call :probes || goto fail
set "SWDEV=%SW%"
:confirm
set PLANET_SEEDS=2001,2002,2003,2004,2005,2006
%PY% -u -m scripts.run_sweep --name therm-read-confirm --tests tests\test_therm_read.py --grid therm_read=remap,nearest --seeds 2001,2002,2003,2004,2005,2006 --workers 8 --control %A% --identity %CAL%\sweep-20261127-195437\%REF% --borrow-control || goto fail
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
%PY% %P112%\ocean_thin.py "%SW%\%A%" "%SW%\%B%" > "%SW%\reviews\ocean_thin.txt" 2>&1 || exit /b 1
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
