@echo off
rem Boundary Length Sweep (5 Dec; journal 212, pass 154). Rule and prediction fixed 5 Dec in journal 212 section 2 before any run.
rem  Why: journal 211 found the 'lengths' speed law reads a node count (own nodes x h / 2), not a length: 0.54 of
rem   Bird's trench on Earth's own plates, and a factor that depends on how rough the boundary is at node scale.
rem  The option (planet_grid.contour.plate_lengths; PARAMS boundary_length; tests\test_contour_lengths.py): 'contour'
rem   reads each plate's trench, ridge and collision as the smoothed contour length of its own boundary beside its
rem   nodes of that type (synthetic caps and bands within 0.7 percent of their true length). No number added. Default
rem   path ('nodes') bit-identical (ident.py, n 48 seed 7 at threads 1 and 2; n 217 seed 9999 at 2). No full-length
rem   pre-check: the option keeps no state.
rem  Arms:
rem   A boundary_length-nodes    control (today's PARAMS). Borrowed: development from sweep-20261205-200937,
rem      confirmation from sweep-20261205-204025 (rift_table-first), first seed re-run.
rem   B boundary_length-contour  the law reads lengths
rem  Two calls: development seeds 1001-1006 (read first), then confirmation seeds 2001-2006.
rem  Prediction, B against A paired (journal 212 2): (1) plate speed, NNR area RMS, window -40..0, B/A median
rem   1.00-1.10; (2) ridge flux B/A median >= 1.00; (3) floor < 10 Myr at 0 Myr median not down by more than 5
rem   percent; (4) plates >= 1 Mkm2 at 0 Myr paired median change within +-3; (5) land within +-1.5 points, land
rem   >= 300 km from water within +-2 points, crossings per Mkm2 within +-1 (no terrain change claimed).
rem  Vetoes on B, both sets: V1 pytest; V2' elevation gates +-300 m on 6 of 6; V3 ledgers (v3_split, v3_per_seed);
rem   V4 detached area <= 0.01; V5 highest node <= 8,850 m or no higher than A's; the basement check ocean_thin_net.py;
rem   no RuntimeWarning or nan in any run.log.
rem  Adoption: a mismeasured input replaced by its measurement (defect fix): B -> PARAMS boundary_length 'contour'
rem   if it passes every veto on both sets. Lines 1-2 say whether the mechanism did what the replay says; 3-5 are
rem   reported. The adopted arm's runs are the new references.
cd /d "%~dp0"
set PY=".venv\Scripts\python.exe"
set CAL=outputs\planet-calibration
set NUMBA_NUM_THREADS=2
set P82=%CAL%\precheck-p82-stepback
set P94=%CAL%\precheck-p94-level
set P95=%CAL%\precheck-p95-v3
set P115=%CAL%\precheck-p115-basement
set P149=%CAL%\precheck-p149-first
set P150=%CAL%\precheck-p150-flux
set REF=rift_table-first
set A=boundary_length-nodes
set B=boundary_length-contour
set GRID=boundary_length=nodes,contour
if /i "%~1"=="confirm" goto confirm
set SEEDS=1001,1002,1003,1004,1005,1006
%PY% -u -m scripts.run_sweep --name boundary-length --grid %GRID% --seeds %SEEDS% --workers 8 --control %A% --identity %CAL%\sweep-20261205-200937\%REF% --borrow-control || goto fail
call :latest
call :probes || goto fail
set "SWDEV=%SW%"
:confirm
set SEEDS=2001,2002,2003,2004,2005,2006
set PLANET_SEEDS=%SEEDS%
%PY% -u -m scripts.run_sweep --name boundary-length-confirm --tests tests\test_plates.py --grid %GRID% --seeds %SEEDS% --workers 8 --control %A% --identity %CAL%\sweep-20261205-204025\%REF% --borrow-control || goto fail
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
%PY% %P150%\flux.py "%SW%\%ARM%" %SEEDS% > "%SW%\reviews\flux_%1.txt" 2>&1 || exit /b 1
%PY% %P94%\level_split.py "%SW%\%ARM%" > "%SW%\reviews\level_split_%1.txt" 2>&1 || exit /b 1
%PY% %P82%\three_factor.py "%SW%\%ARM%" > "%SW%\reviews\three_factor_%1.txt" 2>&1 || exit /b 1
%PY% %P82%\continent.py "%SW%\%ARM%" > "%SW%\reviews\continent_%1.txt" 2>&1 || exit /b 1
%PY% %P82%\hyps.py "%SW%\%ARM%" > "%SW%\reviews\hyps_%1.txt" 2>&1 || exit /b 1
exit /b 0
:fail
echo FAILED, see the messages above
pause
exit /b 1
