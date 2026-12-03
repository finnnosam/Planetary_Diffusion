@echo off
rem Thick Local Precheck (2 Dec; journal 189, pass 134): thickening_local_isostasy True beside its control on todays
rem  default (kernel_units column), full length on the unused seed 1037. A seventh read, never pooled. Rule in journal
rem  189 sec. 1: a veto failing on the arm but not the control stops the Thick Local Sweep; otherwise it runs as written
rem  in journal 177. Reported: F1 crystalline erosion, F2 crust over 45 km, F3 land median (the erosion feedback).
cd /d "%~dp0"
set NUMBA_NUM_THREADS=2
".venv\Scripts\python.exe" -u -m scripts.run_sweep --name precheck-thicklocal134 --grid thickening_local_isostasy=False,True --seeds 1037 --workers 2 --control thickening_local_isostasy-False
