@echo off
rem Billion Year Run (28 Nov; journal 162, pass 116). Asked by the user on 28 Nov: today's default (therm_read
rem  nearest) on seed 1001 for 1,000 Myr, read for drift, crust survival and self-made old lithosphere
rem  (precheck-p116-long\rule.md, written first). Not scored against Earth. Beyond 250 Myr split_rule earth holds
rem  Earth's present breakup rate (a known limit). About an hour on 2 threads.
cd /d "%~dp0"
set PY=".venv\Scripts\python.exe"
set NUMBA_NUM_THREADS=2
%PY% -u -m scripts.simulate_plates --n 217 --seeds 1001 --years 1000 --out outputs\planet-plates\long-1000-seed1001-20261128 --param threads=2 --save-every 10 || goto fail
echo Done: outputs\planet-plates\long-1000-seed1001-20261128
pause
exit /b 0
:fail
echo FAILED, see the messages above
pause
exit /b 1
