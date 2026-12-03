@echo off
rem Kernel Units Precheck (2 Dec; journal 186, pass 132): kernel_units column beside its control, full length on the
rem  unused seed 1036 (a rule that changes accumulated state). A seventh read, never pooled. Read: V3, highest node,
rem  detached area, gates, holes / islands, run.log warnings; then the Kernel Units Sweep.
cd /d "%~dp0"
set NUMBA_NUM_THREADS=2
".venv\Scripts\python.exe" -u -m scripts.run_sweep --name precheck-kernelunits --tests tests\test_kernel_column.py --grid kernel_units=surface,column --seeds 1036 --workers 2 --control kernel_units-surface
