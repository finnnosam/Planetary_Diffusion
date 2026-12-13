@echo off
rem Pass 195, journal 256. Only overflow can affect incision below a lake.
rem Require synthetic agreement within 1 micrometre, at least 95 percent less
rem cut error per frozen world, closed solid and all development vetoes.
rem Fresh controls also check pass 193's rift and flow budget against all six prior seeds.
rem Run without arguments. Then run with probes SWEEP_DIR on the printed path.
setlocal
set PYTHONPATH=.
set PLANET_ROOT_TRACE=0
set PLANET_ARC_TRACE=0
set PLANET_SEEDS=
cd /d "%~dp0"
set PY=".venv\Scripts\python.exe"
set CAL=outputs\planet-calibration
set NUMBA_NUM_THREADS=2
set P82=%CAL%\precheck-p82-stepback
set P94=%CAL%\precheck-p94-level
set P95=%CAL%\precheck-p95-v3
set P115=%CAL%\precheck-p115-basement
set P139=%CAL%\precheck-p139-dock
set P155=%CAL%\precheck-p155-below
set P156=%CAL%\precheck-p156-merge
set P161=%CAL%\precheck-p161-thick
set REF=merge_weld-shares_thermal_water_rule-below
set A=lake_fill_rule-exact
set B=lake_fill_rule-coupled
set SEEDS=1001,1002,1003,1004,1005,1006
set R1=%CAL%\sweep-20261204-190046\reviews\v3_split.txt:dock_spread-area_thermal_water_rule-whole
set R2=%CAL%\sweep-20261205-200937\reviews\v3_split.txt:rift_table-first
set R3=%CAL%\sweep-20261205-214527\reviews\v3_split.txt:boundary_length-contour
set R4=%CAL%\sweep-20261207-121816\reviews\v3_split.txt:%REF%
set R5=%CAL%\sweep-20261211-174751\reviews\v3_split.txt:water_load_rule-displaced
set BASE=%CAL%\sweep-20261212-212628
set R6=%BASE%\reviews\v3_split.txt:lake_fill_rule-exact
if /i "%~1"=="probes" goto probes
%PY% -u -m scripts.run_sweep --name lake-trapping --grid "lake_fill_rule=exact,coupled" --seeds %SEEDS% --workers 8 --control %A% --identity "%BASE%\%A%"
exit /b %errorlevel%

:probes
set "SW=%~2"
if not exist "%SW%\%B%\seed1006\stats.json" exit /b 1
echo Probes on %SW%
%PY% %P115%\ocean_thin_net.py "%SW%\%A%" "%SW%\%B%" > "%SW%\reviews\ocean_thin_net.txt" 2>&1 || exit /b 1
%PY% %P95%\v3_split.py "%SW%\%A%" "%SW%\%B%" > "%SW%\reviews\v3_split.txt" 2>&1 || exit /b 1
%PY% %P95%\v3_per_seed.py "%SW%\%A%" "%SW%\%B%" > "%SW%\reviews\v3_per_seed.txt" 2>&1 || exit /b 1
rem Check pass 193's exact repeats against the original pre-192 band as well.
%PY% %P155%\v3_band.py "%SW%\reviews\v3_split.txt" %A% %R1% %R2% %R3% %R4% %R5% > "%SW%\reviews\v3_band_A.txt" 2>&1 || exit /b 1
%PY% %P156%\v3_terms.py "%SW%\reviews\v3_split.txt" %A% %A% -- %R1% %R2% %R3% %R4% %R5% > "%SW%\reviews\v3_terms_A.txt" 2>&1 || exit /b 1
call :band B || exit /b 1
%PY% %P156%\v3_terms.py "%SW%\reviews\v3_split.txt" %A% %B% -- %R1% %R2% %R3% %R4% %R5% %R6% > "%SW%\reviews\v3_terms.txt" 2>&1 || exit /b 1
%PY% %P139%\dock_stats.py "%SW%\%A%" "%SW%\%B%" > "%SW%\reviews\dock_stats.txt" 2>&1 || exit /b 1
%PY% %P161%\hightail.py "%SW%\%A%" "%SW%\%B%" > "%SW%\reviews\hightail.txt" 2>&1 || exit /b 1
for %%a in (A B) do call :perarm %%a || exit /b 1
exit /b 0
:band
call set "ARM=%%%1%%"
%PY% %P155%\v3_band.py "%SW%\reviews\v3_split.txt" %ARM% %R1% %R2% %R3% %R4% %R5% %R6% > "%SW%\reviews\v3_band_%1.txt" 2>&1 || exit /b 1
exit /b 0
:perarm
call set "ARM=%%%1%%"
%PY% %P94%\level_split.py "%SW%\%ARM%" > "%SW%\reviews\level_split_%1.txt" 2>&1 || exit /b 1
%PY% %P82%\three_factor.py "%SW%\%ARM%" > "%SW%\reviews\three_factor_%1.txt" 2>&1 || exit /b 1
%PY% %P82%\hyps.py "%SW%\%ARM%" > "%SW%\reviews\hyps_%1.txt" 2>&1 || exit /b 1
exit /b 0
