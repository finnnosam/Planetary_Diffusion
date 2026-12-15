# Fast plate experiments

Run these commands in PowerShell at the repository root. Both use the local virtual
environment. Results go to a new `outputs/planet-calibration/preview-*` folder. Neither
command edits a reference or supplies control data to a production sweep.

## A surface or erosion hypothesis on mature worlds

```powershell
& '.\Surface Preview.cmd' --arm water_load_rule=column
& '.\Surface Preview.cmd' --arm crust_density_rule=uniform --arm thickening_local_isostasy=true
& '.\Surface Preview.cmd' --erode --arm marine_diffusion=none
```

The launcher reads the six pass 164 development endpoints at n = 217. No arguments
repeats the first command. To choose another development arm, run
`.venv\Scripts\python.exe -m scripts.preview_surface PATH_TO_ARM --arm KEY=VALUE`.
Use `--help` for usage. Each arm changes the source settings independently.
Only parameters used by the surface solve or selected erosion step are allowed.

The direct comparison takes about six seconds on this machine. It solves for the new
surface and sea level on identical saved columns with the same loading level, mantle
field and plate configuration. With `--erode` both sides redistribute sediment, cut rock
and recompute elevation after one erosion step. There is no new convergence, rifting,
transport by moving plates or longer-term response. A sign reversal after erosion is a
reason to investigate the feedback.

The preview verifies that its control reconstructs the saved map before comparing.
New `stats.json` series include `loading_sea_level_m`, the input to the committed solve.
The saved `sea_level_m` is the output. On earlier displaced-water runs the command
recovers the missing input from the recorded output by solving the model water-volume
equation. Other older rules may have discontinuities and require a recorded input.
The report in `surface.json` includes the source, changes in command order, per-seed
measurements and reconstruction errors.

For mantle loading, use `--arm mantle_water_rule=continuous` on the pass 164 endpoints.
The alternative uses the saved air field, including swells. The reverse comparison needs
an erosion mask that continuous snapshots lack. Even a short series of erosion steps with
fixed mantle forcing can reverse direction under moving plates, as in
[journal 228](journal/228_2026-12-11_pass-167.md).

## Branch from a mature world with the plates moving

```powershell
& '.\Branch Preview.cmd' --arm arc_load_rule=carry
& '.\Branch Preview.cmd' --years 10 --arm flow_slope=column
```

These require a verified development cache for the current defaults.
Pass 209 retired the random residual. The earlier arc cache cannot serve
as a control. After a full six-world development run, use
`& '.\Branch Preview.cmd' build PATH_TO_CONTROL_ARM`. Without a path the
build selects the latest `defaults` sweep arm and verifies its
settings. The build takes about 27 minutes and
stores about 288 MB for six worlds. For another reference or a specific cache
use `.venv\Scripts\python.exe -m scripts.preview_branch --help`.

The simulator advances from −250 to −40 Myr, saves the plate rasters, transfers,
slab history and random streams, then restarts. The build must reproduce every
public field at all nine saves through 0 Myr on every world before the command
marks a cache verified. The files are local development artifacts. Rebuild after
changes to the model or inputs that affect the early history. To check a cache
against the current code after an edit, run the default arm
`& '.\Branch Preview.cmd' --arm arc_load_rule=reset` for the full 40 Myr.

Each trial starts at −40 Myr and changes only subsequent steps. It compares
matching times on the reference trajectory every five Myr, excluding the shared
starting map. All six worlds at n = 217 took about six minutes for 40 Myr.
Use `--years` in multiples of five up to 40. The JSON includes per-world maps'
measurements, continental agreement by area, and the highest elevation.
For an evolving rule, the change begins with the state on hand. Existing converted
arcs have no retroactive load. Results can differ substantially from changing the
same rule at −250 Myr. See [journal 229](journal/229_2026-12-12_pass-168.md).

## A dynamics or code check

```powershell
& '.\Plate Preview.cmd' --years 5 --seeds 1001,1002 --arm flow_slope=column
& '.\Plate Preview.cmd' --n 96 --arm flow_slope=column
& '.\Plate Preview.cmd' --n 217 --years 10 --arm flow_slope=column,flow_geotherm=transient
```

The first command checks two young worlds in about eleven seconds. The second runs all
250 Myr on six coarse worlds for the default and one change in about six minutes.
The third checks ten early steps at production resolution. With no arguments the launcher
runs the three-group benchmark from [journal 227](journal/227_2026-12-11_pass-166.md).

The preview takes 1–250 steps starting at −250 Myr. A ten-step run stops at −240 Myr,
while the ordinary single-world simulator's `--years 10` starts at −10 Myr. Both are young
worlds. Use `--workers` for 1–6 parallel worlds, two threads each. The command accepts
development seeds 1001–1006 and resolutions 96–217. Each additional `--arm` compares
one set of scalar overrides to the same default. Each group saves a short text summary
and JSON with timing, peak and individual samples every five Myr over up to the final
40 simulated Myr. A short run may include the starting state.

These are raw geography measures. Land is a fraction, height shares and lowlands are
percentages, crossings are per million km². The largest connected area above 4 km and
continental area at least 65 km thick are in million km².

**Use coarse runs for implementation checks.** At n = 96 a four-ring neighbourhood
covers over twice the physical width. Crust flow, erosion, remapping and flexural
sampling change too. Even the direction of the thick-root response reversed in the
benchmark. Keep the full [sweep workflow](../../CLAUDE.md#plate-sweep-workflow) for
decisions. A preview omits the test suite, Earth scoring, map rendering, saved trajectory
and integrity reviews.
