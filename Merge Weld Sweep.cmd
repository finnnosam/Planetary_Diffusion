@echo off
rem Merge Weld Sweep (7 Dec; journal 215, pass 156). Rule fixed 7 Dec in journal 215 section 5 before any run.
rem  Why: pass 155's tower (seed 1001, -20 Myr) came through a merge whose default weld copies the nearest small node's
rem   column: seed 1001's merges at -24 and -21 Myr lose 3.5 and make 6.3 percent of the small plate's crust (duplicate
rem   reads, unread nodes, hidden nodes carried twice, seam copies). merge_weld 'shares' is pass 143's conservative
rem   weld under any claim rule (test_merge_weld_shares_conserves_under_nearest; default bit-identical, ident.py).
rem  Arms:
rem   A merge_weld-copy_thermal_water_rule-whole     control (today's PARAMS), borrowed from pass 154's references
rem   B merge_weld-shares_thermal_water_rule-whole   the conservative weld
rem   C merge_weld-shares_thermal_water_rule-below   with journal 214's continuous water loading
rem  Vetoes on B and C, both sets: pytest; gates +-300 m on 6 of 6; V3 (closure 0, pooled band v3_band.py, merge and
rem   hole terms inside the pooled control range); detached <= 0.01; highest node <= 8,850 m or no higher than A's;
rem   basement (ocean_thin_net.py); no RuntimeWarning or nan in any run.log.
rem  Adoption: B -> merge_weld 'shares' if it passes every veto on both sets (defect fix). If B is adopted and C passes
rem   every veto on both sets -> thermal_water_rule 'below' too. Prediction for B (reported): the merge term nearer 0
rem   than A's on at least 5 of 6 seeds of each set; terrain within the seeds' spread.
cd /d "%~dp0"
set PY=".venv\Scripts\python.exe"
set CAL=outputs\planet-calibration
set NUMBA_NUM_THREADS=2
set P82=%CAL%\precheck-p82-stepback
set P94=%CAL%\precheck-p94-level
set P95=%CAL%\precheck-p95-v3
set P115=%CAL%\precheck-p115-basement
set P139=%CAL%\precheck-p139-dock
set P149=%CAL%\precheck-p149-first
set P155=%CAL%\precheck-p155-below
set REF=boundary_length-contour
set A=merge_weld-copy_thermal_water_rule-whole
set B=merge_weld-shares_thermal_water_rule-whole
set C=merge_weld-shares_thermal_water_rule-below
set GRID=merge_weld,thermal_water_rule=copy:whole,shares:whole,shares:below
if /i "%~1"=="confirm" goto confirm
set SEEDS=1001,1002,1003,1004,1005,1006
set R1=%CAL%\sweep-20261204-190046\reviews\v3_split.txt:dock_spread-area_thermal_water_rule-whole
set R2=%CAL%\sweep-20261205-200937\reviews\v3_split.txt:rift_table-first
set R3=%CAL%\sweep-20261205-214527\reviews\v3_split.txt:boundary_length-contour
%PY% -u -m scripts.run_sweep --name merge-weld --grid %GRID% --seeds %SEEDS% --workers 8 --control %A% --identity %CAL%\sweep-20261205-214527\%REF% --borrow-control || goto fail
call :latest
call :probes || goto fail
set "SWDEV=%SW%"
:confirm
set SEEDS=2001,2002,2003,2004,2005,2006
set PLANET_SEEDS=%SEEDS%
set R1=%CAL%\sweep-20261204-202654\reviews\v3_split.txt:dock_spread-area_thermal_water_rule-whole
set R2=%CAL%\sweep-20261205-204025\reviews\v3_split.txt:rift_table-first
set R3=%CAL%\sweep-20261205-221525\reviews\v3_split.txt:boundary_length-contour
%PY% -u -m scripts.run_sweep --name merge-weld-confirm --tests tests\test_plates.py --grid %GRID% --seeds %SEEDS% --workers 8 --control %A% --identity %CAL%\sweep-20261205-221525\%REF% --borrow-control || goto fail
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
%PY% %P155%\v3_band.py "%SW%\reviews\v3_split.txt" %B% %R1% %R2% %R3% > "%SW%\reviews\v3_band_B.txt" 2>&1 || exit /b 1
%PY% %P155%\v3_band.py "%SW%\reviews\v3_split.txt" %C% %R1% %R2% %R3% > "%SW%\reviews\v3_band_C.txt" 2>&1 || exit /b 1
%PY% %P139%\dock_stats.py "%SW%\%A%" "%SW%\%B%" "%SW%\%C%" > "%SW%\reviews\dock_stats.txt" 2>&1 || exit /b 1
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
