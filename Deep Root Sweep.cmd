@echo off
rem Deep Root Sweep (7 Dec; journal 221, pass 161). Rule and prediction fixed 7 Dec in journal 221 section 2 before any run.
rem  Why (precheck-p161-thick): Earth's 55-65 km crust stands 1.2 km above the model's law, 1.5x the equilibrium
rem   densification ('pressure', the law's own upper bound), near uniform-density Airy; the model has 0.17x Earth's
rem   crust >= 65 km and none >= 70 km (Earth 0.70 Mkm2) under foundering at 65 km. The law's own neutral depth is
rem   2.0 GPa / (9.81 x 2830) = 72.04 km.
rem  Arms (crossed; A borrowed from pass 156's adopted references):
rem   A crust_density_rule-pressure_eclogite_thick_m-65000   control (today's PARAMS)
rem   B crust_density_rule-uniform_eclogite_thick_m-65000
rem   C crust_density_rule-pressure_eclogite_thick_m-72040
rem   D crust_density_rule-uniform_eclogite_thick_m-72040
rem  Vetoes on B, C, D, both sets: pytest; gates +-300 m on 6 of 6; V3 (pooled band v3_band.py over 139, 149, 154, 156
rem   references; one-sided event terms v3_terms.py); detached <= 0.01; highest node <= 8,850 m or no higher than A's;
rem   basement (ocean_thin_net.py); no RuntimeWarning or nan in any run.log.
rem  Prediction vs A (window -40..0, six-seed mean, each set; hightail.txt): B, D land above 4 km +0.15 points or more,
rem   land p99 +200 m or more, largest area above 4 km up; C, D crust >= 65 km at least x2 and crust >= 70 km present.
rem  Adoption: of the arms passing every veto and their prediction on both sets, the one whose land above 4 km (mean of
rem   the two sets) is closest to Earth's 1.90 percent. Other measures scored.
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
set A=crust_density_rule-pressure_eclogite_thick_m-65000
set B=crust_density_rule-uniform_eclogite_thick_m-65000
set C=crust_density_rule-pressure_eclogite_thick_m-72040
set D=crust_density_rule-uniform_eclogite_thick_m-72040
set G1=crust_density_rule=pressure,uniform
set G2=eclogite_thick_m=65000,72040
if /i "%~1"=="confirm" goto confirm
set SEEDS=1001,1002,1003,1004,1005,1006
set R1=%CAL%\sweep-20261204-190046\reviews\v3_split.txt:dock_spread-area_thermal_water_rule-whole
set R2=%CAL%\sweep-20261205-200937\reviews\v3_split.txt:rift_table-first
set R3=%CAL%\sweep-20261205-214527\reviews\v3_split.txt:boundary_length-contour
set R4=%CAL%\sweep-20261207-121816\reviews\v3_split.txt:%REF%
%PY% -u -m scripts.run_sweep --name deep-root --grid %G1% --grid %G2% --seeds %SEEDS% --workers 8 --control %A% --identity %CAL%\sweep-20261207-121816\%REF% --borrow-control || goto fail
call :latest
call :probes || goto fail
set "SWDEV=%SW%"
:confirm
set SEEDS=2001,2002,2003,2004,2005,2006
set PLANET_SEEDS=%SEEDS%
set R1=%CAL%\sweep-20261204-202654\reviews\v3_split.txt:dock_spread-area_thermal_water_rule-whole
set R2=%CAL%\sweep-20261205-204025\reviews\v3_split.txt:rift_table-first
set R3=%CAL%\sweep-20261205-221525\reviews\v3_split.txt:boundary_length-contour
set R4=%CAL%\sweep-20261207-131012\reviews\v3_split.txt:%REF%
%PY% -u -m scripts.run_sweep --name deep-root-confirm --tests tests\test_plates.py --grid %G1% --grid %G2% --seeds %SEEDS% --workers 8 --control %A% --identity %CAL%\sweep-20261207-131012\%REF% --borrow-control || goto fail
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
%PY% %P115%\ocean_thin_net.py "%SW%\%A%" "%SW%\%B%" "%SW%\%C%" "%SW%\%D%" > "%SW%\reviews\ocean_thin_net.txt" 2>&1 || exit /b 1
%PY% %P95%\v3_split.py "%SW%\%A%" "%SW%\%B%" "%SW%\%C%" "%SW%\%D%" > "%SW%\reviews\v3_split.txt" 2>&1 || exit /b 1
%PY% %P95%\v3_per_seed.py "%SW%\%A%" "%SW%\%B%" "%SW%\%C%" "%SW%\%D%" > "%SW%\reviews\v3_per_seed.txt" 2>&1 || exit /b 1
for %%a in (B C D) do call :band %%a || exit /b 1
%PY% %P156%\v3_terms.py "%SW%\reviews\v3_split.txt" %A% %B% %C% %D% -- %R1% %R2% %R3% %R4% > "%SW%\reviews\v3_terms.txt" 2>&1 || exit /b 1
%PY% %P139%\dock_stats.py "%SW%\%A%" "%SW%\%B%" "%SW%\%C%" "%SW%\%D%" > "%SW%\reviews\dock_stats.txt" 2>&1 || exit /b 1
%PY% %P161%\hightail.py "%SW%\%A%" "%SW%\%B%" "%SW%\%C%" "%SW%\%D%" > "%SW%\reviews\hightail.txt" 2>&1 || exit /b 1
for %%a in (A B C D) do call :perarm %%a || exit /b 1
exit /b 0
:band
call set "ARM=%%%1%%"
%PY% %P155%\v3_band.py "%SW%\reviews\v3_split.txt" %ARM% %R1% %R2% %R3% %R4% > "%SW%\reviews\v3_band_%1.txt" 2>&1 || exit /b 1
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
