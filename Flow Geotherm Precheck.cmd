@echo off
rem Flow Geotherm Precheck (9 Dec; journal 224, pass 163): flow_geotherm transient (the crust flow reads the
rem  stretched geotherm of thickening not yet warmed; a new carried field, cold) beside its control on todays default,
rem  and with crust_density_rule uniform, full length on the unused seed 1056. A seventh read, never pooled.
rem  Rule in journal 224 sec. 3: a veto failing on an arm but not on the control keeps that arm out of the Flow
rem  Geotherm Sweep, and the failure is the next problem; otherwise the sweep runs as written.
cd /d "%~dp0"
set NUMBA_NUM_THREADS=2
".venv\Scripts\python.exe" -u -m scripts.run_sweep --name precheck-flowgeo163 --grid "flow_geotherm,crust_density_rule=steady:pressure,transient:pressure,transient:uniform" --seeds 1056 --workers 3 --control flow_geotherm-steady_crust_density_rule-pressure
