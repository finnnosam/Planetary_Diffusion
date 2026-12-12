@echo off
rem Mantle Water Sweep, pass 167. Reading rule fixed in journal 228 before launch.
rem Both sets, raw -40..0 Myr. Crossings down >=1 and flat interior +0.5 point or low inland +1 point.
rem At most 10 percent more islands. Land and both lowland metrics each lose at most one point.
rem Check tests, ledgers, elevations, detached area, peaks, basement and logs. Report marine and heights.
rem Run normally for development, then call with confirm for confirmation.
setlocal
set PLANET_ROOT_TRACE=0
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
set A=mantle_water_rule-lagged
set B=mantle_water_rule-continuous
set G1="mantle_water_rule=lagged,continuous"
if /i "%~1"=="confirm" goto confirm
set SEEDS=1001,1002,1003,1004,1005,1006
set R1=%CAL%\sweep-20261204-190046\reviews\v3_split.txt:dock_spread-area_thermal_water_rule-whole
set R2=%CAL%\sweep-20261205-200937\reviews\v3_split.txt:rift_table-first
set R3=%CAL%\sweep-20261205-214527\reviews\v3_split.txt:boundary_length-contour
set R4=%CAL%\sweep-20261207-121816\reviews\v3_split.txt:%REF%
set R5=%CAL%\sweep-20261211-174751\reviews\v3_split.txt:water_load_rule-displaced
%PY% -u -m scripts.run_sweep --name mantle-water --grid %G1% --seeds %SEEDS% --workers 8 --control %A% --identity %CAL%\sweep-20261211-174751\water_load_rule-displaced --borrow-control || goto fail
call :latest
call :probes || goto fail
echo Done: development %SW%
exit /b 0
:confirm
set SEEDS=2001,2002,2003,2004,2005,2006
set PLANET_SEEDS=%SEEDS%
set R1=%CAL%\sweep-20261204-202654\reviews\v3_split.txt:dock_spread-area_thermal_water_rule-whole
set R2=%CAL%\sweep-20261205-204025\reviews\v3_split.txt:rift_table-first
set R3=%CAL%\sweep-20261205-221525\reviews\v3_split.txt:boundary_length-contour
set R4=%CAL%\sweep-20261207-131012\reviews\v3_split.txt:%REF%
set R5=%CAL%\sweep-20261211-181820\reviews\v3_split.txt:water_load_rule-displaced
%PY% -u -m scripts.run_sweep --name mantle-water-confirm --tests tests\test_plates.py --grid %G1% --seeds %SEEDS% --workers 8 --control %A% --identity %CAL%\sweep-20261211-181820\water_load_rule-displaced --borrow-control || goto fail
call :latest
call :probes || goto fail
echo Done: confirmation %SW%

exit /b 0
:latest
for /f "delims=" %%d in ('dir /b /ad /o-n %CAL%\sweep-2026*') do (set "SW=%CAL%\%%d" & exit /b 0)
exit /b 0
:probes
echo Probes on %SW%
%PY% %P115%\ocean_thin_net.py "%SW%\%A%" "%SW%\%B%" > "%SW%\reviews\ocean_thin_net.txt" 2>&1 || exit /b 1
%PY% %P95%\v3_split.py "%SW%\%A%" "%SW%\%B%" > "%SW%\reviews\v3_split.txt" 2>&1 || exit /b 1
%PY% %P95%\v3_per_seed.py "%SW%\%A%" "%SW%\%B%" > "%SW%\reviews\v3_per_seed.txt" 2>&1 || exit /b 1
for %%a in (B) do call :band %%a || exit /b 1
%PY% %P156%\v3_terms.py "%SW%\reviews\v3_split.txt" %A% %B% -- %R1% %R2% %R3% %R4% %R5% > "%SW%\reviews\v3_terms.txt" 2>&1 || exit /b 1
%PY% %P139%\dock_stats.py "%SW%\%A%" "%SW%\%B%" > "%SW%\reviews\dock_stats.txt" 2>&1 || exit /b 1
%PY% %P161%\hightail.py "%SW%\%A%" "%SW%\%B%" > "%SW%\reviews\hightail.txt" 2>&1 || exit /b 1
for %%a in (A B) do call :perarm %%a || exit /b 1
exit /b 0
:band
call set "ARM=%%%1%%"
%PY% %P155%\v3_band.py "%SW%\reviews\v3_split.txt" %ARM% %R1% %R2% %R3% %R4% %R5% > "%SW%\reviews\v3_band_%1.txt" 2>&1 || exit /b 1
exit /b 0
:perarm
call set "ARM=%%%1%%"
%PY% %P94%\level_split.py "%SW%\%ARM%" > "%SW%\reviews\level_split_%1.txt" 2>&1 || exit /b 1
%PY% %P82%\three_factor.py "%SW%\%ARM%" > "%SW%\reviews\three_factor_%1.txt" 2>&1 || exit /b 1
%PY% %P82%\hyps.py "%SW%\%ARM%" > "%SW%\reviews\hyps_%1.txt" 2>&1 || exit /b 1
exit /b 0
:fail
echo FAILED, see the messages above

exit /b 1
