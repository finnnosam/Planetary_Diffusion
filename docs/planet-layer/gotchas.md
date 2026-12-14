# Gotchas

Traps found in passes 1–110, kept so they are not found again. Read the parts that touch what you are changing. Each
item names the journal entry with the full story where it has one. Add to this file when a new trap is found; remove an
item when the code no longer allows the trap.

## Runs, identity and borrowing

(From the working rules before 26 Nov, unchanged except where marked.)

- **Never link `data/` into a folder that will be removed** (pass 141, journal 198 §5). A directory junction from a
  temporary git worktree to the real `data/` let `git worktree remove --force` delete most of the Earth data. For
  identity baselines at an older commit, set `PLANET_DATA` to the real folder instead of linking it (`planet_grid.paths`
  reads it), or copy only the files needed. If a junction exists, remove it alone first (`cmd /c rmdir <link>`, no
  `/s`) and check that its target is still there before removing anything around it.
- **Writing a `.cmd` from a Python heredoc** (passes 142 and 145): a doubled backslash in the heredoc can reach Python
  as a single one, so `%SW%` followed by a backslash and `reviews` becomes a carriage return. Build backslashes from
  `bytes([92])` (or `os.sep`), and check the file has as many CR as CRLF before launching.
- **`sweep.json` does not record the sweep's `--name`** (pass 143). A waiter must find the new sweep folder by its
  time stamp (the folder created after launch), not by the name.

- **Borrow from the matching control arm.** The reference must have a finished run for every requested seed and
  the same duration and snapshot cadence. Use the confirmation reference for confirmation seeds. A missing seed
  or incompatible cadence or duration stops the sweep before simulation. A check-seed difference triggers fresh
  runs for the other controls. The [plate sweep workflow](../../CLAUDE.md#plate-sweep-workflow) lists the command
  and current references. Read `<control>/borrowed.txt` and `borrowed.json` for the actual outcome. A speed-up
  checked at `threads` 1 broke identity at `threads` 2 in pass 102 (journal 137 §1). Use the sweep's two threads
  for the full control replay.
- **Borrowed runs can share files.** Keep existing run `.npz` and `.json` files read-only when analyzing them. A
  hard link shares writes with its source and keeps the file's space allocated while either link exists. Borrowing
  falls back to copies when hard linking fails. On this machine the hard-link tests need NTFS link access, which the
  restricted shell denied during the first speed check (journal 155).
- **Cloud pre-checks run on seeds outside the sweep's six** (user, 31 Oct): 1007 first, then 1008, ... (1033 is the next unused; 1032 was the pass-110 full-length pre-check, 1031 the pass-109 one, 1030 pass 108's, 1029 pass 107's, 1028 the pass-105 trace and its warm state, re-used in passes 106–108; 2001–2006 are reserved for confirmation) (never used
  before 31 Oct). A cloud run of seed 1001 shares its start with Windows' 1001, so it is a correlated sample; an
  unused seed is an independent one, and the pre-checks stop tuning toward one seed. Run its control beside it (the
  old cloud-1001 numbers do not carry over). Report it beside the six-seed means as a seventh read; it is not pooled
  into a rule fixed on six seeds. Paired probes may use any seed (they compare arms on the same states).
- Runs drift apart from the first steps. Measure an effect smaller than that drift paired, on the same states.
- Run step-by-step identity checks at both one and two threads against a baseline taken at the same thread count.
  Call `sim.state()` once at initialization and after every step, as `simulate_plates` does. `state()` updates sea
  level, which the next elevation solve uses for wet loading. Extra state reads can change the trajectory.
- Sweep folders are named only by the parameters that differ (`MAX_NAME` 80, else `combo-NN`). Shared parameters go in
  `sweep.json`, per-combination ones in `<combo>/params.json`. Runs save `params_effective`. Reviews read older runs
  with `crust_review.LEGACY_DEFAULTS`.
- `planet_meso_check --landscape latest` prefers the newest theta calibration, so pass explicit landscape folders.
- Continental crust in the reviews is label-free: total (crust + sediment) ≥ 20 km on both sides (`crust_review` at
  46 km; `margin_width` on CRUST1.0's 1° cells via `to_crust1_cells`). The flag reading is printed beside it.
- Sweeps save every 5 Myr over the last 40 (`sweep_plates --save-every`, default 5; pass 48). The landscape stage needs
  every Myr: rerun the chosen seed with `simulate_plates` (default 1).
- `PARAMS` are the working baseline (since 29 Oct): a bare run is the current model. New code reads `data/` and
  `outputs/` through `planet_grid.paths` (`DATA`, `OUTPUTS`), never from paths relative to a file.
- Repeat check (pass 104): `precheck-p104-repeat/rep.py <n> <seed> <threads> <steps> <out.json>` writes the md5 of every
  `state()` array per step; run it twice (or on two code versions) and compare the files.
- Pre-check seeds used so far: 1007–1032 (pass 112 used none: its traces replayed development seeds 1001, 1002 and 1004 as probes; 1032 the pass-110 full-length pre-check, 1031 pass 109's, 1030 pass 108's,
  1029 pass 107's, 1028 the pass-105 trace and its warm state). 2001–2006 are confirmation seeds only. Earlier pre-checks
  ran in the cloud workspace, whose trajectories differ from this machine's: their numbers do not carry over.
- **V1 reads the default path only.** The sweep's pytest runs with today's PARAMS, so it does not test the arm. Before
  adopting an arm, run the planet tests with the arm's settings put in PARAMS (pass 111: the Rift Area Sweep's C
  passed every veto as run, then failed 11 tests as the default, two of them an unbooked thinning of oceanic crust).
- Launching a `.cmd` from Claude Code's shells: the tool shell sets `NoDefaultCurrentDirectoryInExePath=1`, so
  `call "Name.cmd"` fails with "is not recognized" even in the right folder; write `call ".\Name.cmd"` (pass 111).
- **A replay matches a sweep run only if it runs as the sweep does**: `threads` 2 in the params, `NUMBA_NUM_THREADS=2`,
  `t0=-250` for a 250 Myr sweep, and `state()` at initialization and after every step. Without these a
  replay of a failing seed can run clean (pass 112: seed 1004's NaN was not reproduced until all four matched). Check
  a replay against the sweep's snapshots before trusting it (`precheck-p112-transfer/nan_probe.py` does).
- **A closing factor is only as good as its denominator.** Rescaling a set of increments to a target volume divides by
  their sum; when the target sits on nodes outside the set, the sum can be denormal and the factor infinite (pass 112's
  first return). Close only the part the set can hold, and book the rest.
- **Under the remaps, the nodes the world reads are the material it changed**, whether or not the plate still owns them
  (the 'read' return gives increments to every read node). Excluding hidden or new-crust contributors leaves a cell's
  loss with no one to take it (pass 112's second return booked 0.15% of the returned loss that way).
- A sweep's parent process can end unseen with its tab (pass 112, 17:54, cause unknown): the workers finish and write
  their runs, but `results.json` stays partial and the borrow and reviews never run. If a tab is gone, look at
  `results.json` and the run folders before reading anything.
- **Pass an explicit sweep path to reviews and probes.** `run_sweep` pins its built-in reviews to the completed
  sweep. Some standalone `--latest` options can pick a different sweep or a `sweep-*-pytest.txt` log (journal 155).
  Check `reviews/status.json` for command exits and read the review output for verdicts. `tools/compare_runs.py`
  can print `DIFFERENT` with exit code zero. Read the last verdict in `reviews/identity.txt` when it ran and the
  check-seed verdict in `borrowed.txt` when borrowing was requested.

- **Speed changes must keep the bits** (journal 154). `prange` is safe only over iterations that write their own
  outputs, with max or integer reductions; a floating-point sum split across threads changes the result. Moving numpy
  code into numba also changes bits: numpy's `exp` / `log` are its own SIMD versions and differ from numba's in the last
  place. Check any speed change with `precheck-speed/ident.py` + `compare.py` against the old code's fingerprint.

- **A launcher's "latest sweep" by name order can pick the wrong folder** (pass 114, journal 159). `dir /b /ad /o-n sweep-*` sorts by name, and `sweep-speed-…` sorts after `sweep-2026…`, so the probes ran on a speed folder and the second call never started. Match `sweep-2026*` (as `Thermal Read Sweep.cmd` now does), or take the path the runner prints.
- **A uniform shift is a poor prior for coast measures** (pass 114, journal 159). Lifting the whole continent by the lithosphere term's mean predicted the shore step +90 m. The real change, concentrated where ages changed, gave −122 / −128 m. Use such a prior for area totals (land, its sign held to 0.1 point), not for coast shape.

- **`stats.json`'s `present.erosion_totals_km3` are km³ totals, though the keys end in `_m3`** (pass 115, journal 160). Dividing them by 10⁹ again turned −485 km³ into "−0.0" and hid the cause of pass 114's thin basement.
- **A veto's premise must hold for every process it counts** (pass 115). `ocean_thin.py` reads any oceanic node below 7 km as the return's unbooked thinning, but `ocean_crust_erosion` also cuts new ridge crust that stands above sea, and books it. Read the deficit against `ocean_crust_eroded_subaerial_normal_m3` and the return's shortfall, clamp and unplaced terms before calling it unbooked.

## Earth Start sensitivity

[Pass 170](journal/231_2026-12-12_pass-170.md) varied only the initial plate velocity vectors by 1% in
three opposite pairs. All seven free runs shared the starting surface and random streams. See the local
[results](../../outputs/plate-origins-170/results.md#sensitivity), [chart](../../outputs/plate-origins-170/sensitivity.png)
and [atlas](../../outputs/plate-origins-170/index.html). These outputs are outside Git.

Each entry is the percentage of the globe that switches between land and water across two runs at the same
date, weighted by native grid area (raw / marine). The first column of results gives the median of six
comparisons with the unperturbed run. The others compare the full 250 Myr histories with the old and new
[mantle timing](journal/267_2026-12-13_pass-206.md), using the [pass 198 atlas](../../outputs/earth-motion-198-conserved/comparison/index.html)
and [pass 206 atlas](../../outputs/earth-start-206-arc/comparison/index.html).

| Elapsed Myr | Pass 170 perturbations | Timing change, free | Timing change, prescribed |
|---:|---:|---:|---:|
| 10 | 0.50 / 0.30 | 0.53 / 0.41 | 0.50 / 0.46 |
| 50 | 3.47 / 3.47 | 2.14 / 2.80 | 1.74 / 2.02 |
| 100 | 12.74 / 12.66 | 6.21 / 6.24 | 1.95 / 1.97 |
| 250 | 25.75 / 25.73 | 23.33 / 23.45 | 3.02 / 2.72 |

Map divergence alone cannot establish improved accuracy. Pass 170 used older physics and predates the
historical relief inversion. Its spread gives context for free motion. Estimating the noise floor for
prescribed Earth would require a matched ensemble under prescribed motion.

## Watch-points and known defects (STATE §6 as of pass 110, unchanged)

- **Reading the state used to move the sea level; since pass 136 it does not** (journal 193). `state()`,
  `elevation()` and `surface()` are reads; the step ends with `commit_surface()`, the solve `state()` used to make
  after every step, so sweep runs (read once per step) are bit-identical to before and runs read any number of times
  follow the same trajectory. Two consequences: (1) after changing the world or `sim.p` by hand, call
  `commit_surface()` before `state()`, or `state()` returns the old map; a hand change that moves the sea a lot (C
  off: ~65 m) needs a few commits to reach its own level, one lagged solve leaves ~30 m in a thin-crust offset;
  (2) `sim.sea_level` after `sim.elevation()` is the stored level, not the one that elevation solved: take the level
  from `surface()`. Old `precheck-*` scripts that read it the old way give the stored level now. The pass-105 trace's
  `quiet_state` is no longer needed (harmless).
- **The committed map is one lagged solve, and the solve jumps at the sea** (journal 193, R3). One more solve on a
  frozen state flips ~0.5–1 Mkm² of land and water for a sub-metre level change; it converges in 3–4 solves. Three
  switches at the sea jump: the thermal term's water loading (0.45 |dl|; `thermal_water_rule` 'below' built, off,
  pass 137) carries a third to a half of it by area, the flexural `c_dry` / `above` switches the rest.
- **Single-node crust spikes** (pass 137): continental nodes 20+ km thicker than all eight neighbours appear in
  17–28 saved snapshots per seed in every run; one reached 50.8 km and 9,540 m (V5) on a diverged trajectory. A
  changed trajectory can fail V5 through them without the change touching the crust.
- **Net area can hide wrong crust under the remap** (journal 192): pure transform motion on n = 217 leaves
  0.6 Mkm² unclaimed and as much doubly claimed per Myr at oblique orientations; the unclaimed part is born as new
  ocean at age zero. Count gross created and consumed area and age resets, not the net.

- **The thermal age is a bad state variable where Lamb's L is flat** (pass 111, journal 150). `lith_frame` 'lamb'
  holds L at 114 km over 270–770 Myr and at 178 km from 1,750 Myr (slopes 1e-6 km/Myr), so
  `thickened_therm` → `age_of_thickness` turns any collision gain into a jump to the stretch's end (300 → 770 Myr,
  1,800 → 3,600 Myr for a 0.01% thickening). L barely moves at the jump, but the node then ages along the steeper
  stretch after it, and any averaging of ages (the 'overlap' read) mixes in age space, where L is concave. Under
  'overlap' the continents' mean lithosphere age rises 5.5 Myr per Myr of run (median 3,600 Myr by 0 Myr); under
  'nearest' 1.3. Read the age's clock bound (the mean may rise at most ~1 Myr per Myr without resets) before reading
  L or the datum level. **The effective age is an inverse-table clock, not a measure of support** (review of 27 Nov,
  journal 151 §2): 4 m of thickening on a 40 km column takes 1,800 Myr to 3,600 Myr while L changes by ~0.002 km, and
  material selection moves an area mean. Measure L, column mass and uplift in km and m on persistent parcels.
  **Measured (pass 113, journal 158):** the bias is in the state, not the display. Under 'overlap' every world node
  whose age changes writes its nine-point mean age back to its nearest plate node, and that ratchets the continent's
  mean L up by +61 km over 250 Myr. The world's own display mixing is +0.15 km. A one-step check of the display alone
  misses it; book the write-back (`precheck-p113-lith/lith_budget.py`).
- **A floor enforced on the averaged input is not enforced on each recipient** (review of 27 Nov; journal 151 §3).
  Under `remap_rule` 'overlap' the return spreads a world cell's change over every plate cell under it. A forearc cut
  limited to the world cell's removable excess then lands on contributors with nothing to remove, and the per-plate
  net correction moves basement that no process touched. Seed 1001 over 250 Myr: 55% / 45% of 29,591 below-floor
  crossings; the correction's share grows late (66% in the last 50 Myr). A global clamp hides this and creates crust
  while passing the floor assertion. Debit only available material, book any shortfall, and test on a small known
  example (`outputs/review-astra/2026-11-27/remap_trace.py` counts the crossings by term).

- **The orogeny-age hand-off** (journal 141 §1 item 4; **fixed in pass 105**, journal 142 §1): NaN in
  `orogeny_age_myr` is the validity mask (no orogeny recorded, or no plate; old crust), a finite 0 an active belt;
  readers must not turn NaN into 0. Every landscape and meso result before 23 Nov carries the old defect (active belts
  as old rock); `--age-rule legacy` reproduces it for replays. `run_planet_landscape` computes the erodibility every
  run (never from a cached forcing) and refuses a forcing folder built for another plate run.
- **The return transfer and the composition's read** (journals 143–144): `composition._update_rasters` ('read') gives a
  step's increments to the plate nodes the world read (the mean when two read one); ~6.8% of continental plate nodes
  get nothing per step, but that is not what roughens the next composition (pass 107: giving them a neighbour's
  increment, the world's end state, or halving the shared reads changes nothing; the forward map is worse because it
  moves ~7% of the world's changes onto a neighbour's material). The nearest-node maps between the world grid and a
  rotated copy cannot be one to one: the cube's cells differ in size across a face, so the rotated grid is denser in
  some places and sparser in others. Every step's surface is a repaired one (erosion takes back ~2/3 of what the
  composition adds).
- **`remap_rule`** (pass 108, off; 'overlap' failed V3 in the Remap Sweep, now in the Rift Area Sweep with `rift_area` 'plates'): the composition's view is an area mean of the plate
  cells under each world cell (crust type and orogeny age stay the nearest node's), so a plate raster read by nearest
  node is rougher than the view (663 → 709 m crust roughness over 20 traced steps under 'overlap', 673 → 772 under
  'tent'); read the plate rasters through the composition, not by nearest node. The return is exact per plate and crust
  type (net, by an additive correction; pass 109: separate gain / loss rescaling blew up to inf), plate crust clamped
  at zero (`return_thick_clamped_m3`), so the crust budget's update part no longer carries nearest's writeback loss
  (−0.146 of crystalline erosion on seed 1031, control +0.011; −0.123 … −0.177 on the Remap Sweep): the rift's opened
  area showed through (pass 110; `rift_area` below). `trace_shore.py --floor`
  (`precheck-p108-floor/`) reads `ret_*` by nearest node, so under a remap only `ret_next` (built by `_world_from`) is
  the composition's read.
- **`rift_area`** (pass 110, off; 'plates' in the Rift Area Sweep): under 'world' the pure-shear zone gives the gap's
  world cell volume while the plates switch on, over the gap, the owning plate's unmasked nodes whose forward nearest
  node is it (~0.91 of the area; 13% of gaps open nothing, about half more than their cell): the update part carries
  the difference (−0.47 km³/yr on the warm state). 'plates' strains by that opened area (`_opened_area`, computed in
  `_rift` with this step's rotations and ownership, the set `_update_rasters` switches on); a gap that opens nothing
  takes no volume and is shown as the zone's crust (Tbar), carried by no plate (`rift_unopened_nodes`). The rift's area
  ledger and `rift_stretched_m3` count the opened area under 'plates'. `rift_pure_shear` takes `opened` (default the
  cell areas: the old kernel bit for bit).
- **A non-finite run stops a sweep at scoring** (`sweep_plates.score`, pass 109): read `run.log` for `nan` and every
  pre-check's log for `RuntimeWarning` (pass 108's two overflow warnings per overlap run were the early sign).
- **The trace** (`precheck-p105-trace/trace_shore.py`): it wraps `_world_from`, `_erode` and `_update_rasters` on the
  instance and restores the sea level after every extra solve (`quiet_state` for `state()` too): traced = untraced
  field by field (`check-identity`). A harness that calls `state()` an extra time moves the trajectory (the next
  solve's loads read the sea level).
- **A one-arm sweep is named `combo-01`** (journal 141 §5): with a single combination nothing differs, so
  `sweep_plates` falls back to `combo-NN`; a `.cmd` that names the control by its grid value (`rift_traction-True`)
  then matches nothing, and the coast reviews, `identity` and any step that names the folder fail. Name the control
  `combo-01` there, or fix the naming before the next one-arm sweep.
- **Selection on elevation** (journal 141 §1): a band picked by low elevation (the drowned normal band) sits on the
  field's lows under any placement (rotations give 4.02–5.70%); read entrants and exits with water re-solved before
  reading a field's share of a band.
- **`rift_traction`** (default since pass 104): the flow's traction enters `_cut_forces` only (the ranking, the
  tension test, the cut chosen), not the split rate (Earth's production / L) or the plate motions (`force_law`
  'lengths'); the velocity is D's scaled per degree like its topography (`MantleFlow.placed_velocity`; the plate-blind
  part of the field has no flow); moot without `dyn_rule` 'slabs'. `PREDATING` False for older runs.
- **Repeatability at `threads` 2** (pass 104): ducc0's threaded adjoint did not repeat run to run (the slab record's
  coefficients from step 7), so no borrowed control had ever borrowed; the adjoint now runs on one thread (`point_alm`,
  `SphereFlexure.deflection`). Check a change on the default path, and a run against itself, at `threads` 1 and 2 in
  the device shell (`precheck-p104-repeat/rep.py`); `Repeatable Control.cmd` tests it on Windows. A new call of a
  ducc0 adjoint (`adjoint_synthesis_general`) takes `nthreads=1`.
- **`flow_placed` 'earth_corr'** (default since pass 102; moot unless `dyn_rule` 'slabs' with `flow_power` 'measured'):
  the plate-blind rest (0.81 of the power, nearly all of l ≥ 3) is selected by the continents like any field (journal
  137 §3). Tests that exercise the hand-over as built pin 'all'. The snapshot's `flow_topography_alm_m` is
  the placed part only; the reviews read `dynamic_topography_air_m` (the whole field with swells) for the spectrum and
  P-b. `EARTH_SLAB_CORR` is noisy at l ≥ 4 (inside the band of unrelated fields; r² ≤ 0.16 there); negatives clip to 0.
  The rest's knots come from the measured field's stream after the start's knots, so any change to the start's draws
  changes the rest too.
- **`flow_power` 'measured'** (default since pass 100, with `dyn_rule` 'slabs'): the record starts empty, so the start's
  field is 'measured' (same stream) and hands over in one `dt_knot_myr`; the review's D bands P-a / P-e do not apply
  (its share is Earth's by construction, its velocity the unscaled flow's); P-c reads nan at the sweeps' save cadence.
  The rescale amplifies the flow's weak high degrees (its P30/P2 ~10⁻³ against Earth's 0.035): the slab pattern stands
  at l ≳ 15, where Earth's signal is mostly lithosphere and upper mantle (Davies et al. 2019). The field puts the
  ridges on highs (+229 m on floor 0–10 Myr; the floor law is Earth's normal floor, which already holds Earth's mean
  residual there) and the continents' interiors on highs (pass 100). Tests that exercise D as built name
  `flow_power` 'flow'.
- **`start_cover` 'accommodation' needs a field at the start**: with a bare level nearly collinear with the crust (no
  dynamic field) its regression weights grow large and Earth's thickest cover lands on thick crust (pass 99's first
  build: a 9.5 km start node). Any rule that changes the start's field must keep one.
- **`marine_diffusion` 'none'** (default since pass 98): the plate layer only (the landscape stage keeps `Kd_marine`);
  deep submerged nodes away from the shelf law and the gravity paths change only by deposits; the gravity paths
  deposit only, so steep submarine slopes are not relaxed (the margins band failed on the means, 201 km / 13%).
- **`start_cover`** (default since pass 97): the bare level is the model's local terms (Airy line before the rim, C, the
  air-loaded field at the start), not the start's isostatic solve with flexure (ranks only); the regression weights
  use the start's own r(crust, bare) (Earth's is +0.405, the start's ~+0.6–0.7); R² capped at 0.99; moot on a bare start.
- **`sediment_rock`** (default since pass 96): the loose cover goes to the kernel in solid metres (the 'cover' law's
  approximation); rock lost per substep by cuts below the loose cover; merges and piece transfers stack rock with the
  sediment; the world's rock is clipped to its sediment. Needs `sediment_entrainment` 'cover' (tests that pin
  'bedrock' pin `sediment_rock` 'none').
- **The sea follows the continents** (pass 95): read land with the sea on the datum and `basin` (young floor).
- **V3 per seed**: a seed's crust residual can leave the control's range from merge steps, holes or the raster update
  alone: read `v3_split` before reading it as a leak (passes 97 and 98 passed by the update-share clause).
- **The update-share clause covers only the update** (pass 142, journal 199 §4). A residual outside the control's
  range passes by the clause only if the update carries the excess and its share is in band. A residual carried by
  holes and merges, systematic across seeds, is crust made or lost outside the physics: it fails, whatever the
  update share. Read the event terms against the control's range too.
- **One control set is too narrow a band** (pass 155, journal 214). The default's own update share reached −0.174 on
  one seed's last 40 Myr in a later sweep, beyond the −0.167 band pass 139 failed 'below' on. Read the residual and
  share ranges pooled over the default-path control sets on file (`precheck-p155-below/v3_band.py`).
- **The event-term check is one-sided** (pass 156, journal 215). A merge or hole term *above* the pooled control
  maximum is crust made outside the physics and fails. A term below the controls' range is less crust made, often the
  result of a conservation fix (the conservative weld left fewer gaps for hole refills). Pass 156 wrote it two-sided
  and failed its own fix on that letter. `precheck-p156-merge/v3_terms.py` prints both sides.
- **The basement veto counts only the subaerial cut** (pass 144, journal 201). The surface kernel also cuts normal
  oceanic crust under the sea (young ridge crest just below sea level); runs book it in `ocean_crust_eroded_m3` and,
  from pass 144, in `ocean_crust_eroded_submerged_normal_m3`. `ocean_thin_net.py` prints the reading that counts it
  beside the veto; a deficit it explains is booked erosion, not a leak.
- **A refill that copies a whole column makes crust** (pass 143, journal 200). `plate_holes` and `merge`'s seam fill copy
  a neighbour into an empty node; when the world already read that cell from the neighbour (claim_rule 'coverage', where
  a plate owns cells it covers more than half of), the copy is new volume. Under 'coverage' continental refills spread
  their source's column (`spread_columns`); the default weld is also not conservative (0.11 of the small plate read by
  no node, 0.05 twice on seed 1001), and its seam fill happens to make up the difference.
- **Oceanic crust is cut on few seeds** (pass 146, journal 203). A ridge crest rises above the sea and is eroded on
  about one trajectory in six (5 of 30 under 'coverage'; none of sixteen unused-seed runs 1044–1055). A probe that
  needs the event should first count how often the sweeps' `ocean_thin_net` shows a deficit, and check that it reads
  a known case (seed 1043 to −230 Myr) before a null result is read as evidence.
- **`backarc_extension`** (default since pass 93): ~20% of the expected area is taken; read `backarc_area_m2` /
  `backarc_expected_m2` beside the thin share; continental upper plates only; its thinning and strips cancel in
  `crust_budget` (the residual shows their jitter); Earth's regime shares rest on regional signs (journal 119 §2).
- **Tests pin what they were set on**: the old margins (`test_lithosphere`'s gate test, `test_torque_law_keeps_the_ledgers`:
  `backarc_extension` False, rollback 17), Artemieva's frame, a bare start (`start_sediment` 'none', journal 116 §7),
  the copula start (`test_start_sediment`'s cover test); `test_isostatic_elevation` reads the run's floor law; the
  Airy-column and weld tests pin `lithosphere` 'none'; exact compares need `threads` 1; tests counting the landscape
  kernel patch the kernel their entrainment rule calls.
- A rule that accumulates state gets a full-length cloud pre-check (journal 102); start it detached (`setsid nohup` from
  a launcher script) when two runs need more than the cloud's 2-hour background limit. The cloud's pytest needs
  `outputs/pytest-tmp` to exist (the conftest's basetemp); without the Earth reference files 11 tests skip.
- Towers. Read the coverage beside each seed in `max_elevation.txt` (V5). From pass 203 a fresh standard run records
  251 finished states including the start in `stats.json`. Older and borrowed runs can have only 30 saved maps.
  In pass 203 one such review missed 2,098 m. Compare the same coverage before invoking the control exception.
  Keep the pre-erosion input separate. Split a high with `precheck-p65-towers/tower_support.py` (ETOPO's highest
  node 5,747 m). Edge measures at 0 Myr are one snapshot. Read the window (`precheck-p71-window/edge_window.py`).
- A new term in `surface.elevation` goes into `elevation_check` in the same pass (journal 92). The young-ocean gate is
  local Airy while the model has flexure (Te 30 km): loaded margins can push a 0 Myr reading past ±300 m (journal 110 §5).
- Reviews read a run's own parameters; older runs take `crust_review.PREDATING` (incl. `start_cover` 'copula',
  `marine_diffusion` 'uniform'): add a key when a PARAMS default changes.
- `isostasy.EARTH_FLOOR_DEPTH_M` depends on the ocean's compaction law and densities: recompute if they change.
- **Müller 2019 v2** ([pass 187](journal/248_2026-12-12_pass-187.md)). Flat-slab outlines can share a trench with
  two plates. pyGPlates then rejects a unique overriding side. For boundary statistics use the stripped topology in
  `precheck-p187-slabs/paths.py`. Keep the full model separately for reference polygons. One unrelated Eurasian
  network uses a SlabEdge. Do not drop all features of that type. Use the corrected belts in `outputs/earth-slabs-187/events.npz`.
- Reading Earth: seismic L in subduction zones may include the slab; CRUST1.0 bins carry its errors (read beside distance
  inland and Lamb's means); the label-free continent includes plateaus and arcs (read small pieces by type); GlobSed's
  medians are flat at ~100 m on 25–95 Myr floor (read means); the thick tail counts crust + sediment; Holdt's field on
  the continents combines 10,874 oceanic and 3,777 continental points in one smooth global fit (journal 141; only seven
  seismic points fall on the 46 km drowned-normal mask), so Earth's z − dyn is a gridded estimate, not an observed
  field-free Earth; `shelf_profile`'s Earth sample leaves ice-sheet nodes out but counts land under ice as land.
- Reading the planet: a plate snapshot's `elevation_m` is relative to sea level; nearest-node sampling loses ~17% of
  continental sediment increments (~4% of pelagic); a node can keep a dropped plate's id (reviews skip it); rifted
  margins read with the flag (`rift_production`); the survival record's 'lost' end includes landings off the crust;
  erosion is measured by recording it (`precheck-p59-export/erosion_record_run.py`); the plates veto is T1 alone; the
  snapshot field `tectonic_thickening_m` is the last step's, not cumulative; `dyn_tail` reads crystalline ≥ 30 km,
  `continent.py` total ≥ 30 km with the flag (their quantiles differ).
- `crust_flow_rule` other than 'fitted': steady geotherm; read the ceiling's share (`crust_flow_capped_edges`).
- **Inland distance depends on what counts as water** (review of 27 Nov). `geography`'s `far300` measures from any
  water node, so isolated depressions make coasts. `far300_sea` measures from the largest connected water body only.
  On A, the low share among far land is 3.6 against Earth's 19.4 on the first and 11.9 against 22.0 on the second.
  Read both side by side. Neither says which depressions should be lakes, dry basins or seas, and the sea solve
  (`isostasy`) counts every node below the level regardless of access.
- **C's coast has costs the crossing count does not show**: shallow water 0–200 m and the shore step (`shelf200`,
  `coast_step` in `geography`). Count them in any terrain claim for C.
- **Elevation at equal crust thickness** (review of 27 Nov): A has more 60–65 km crust than Earth on 1° cells but
  stands 1.2 km lower there, while its 45–50 km crust is already higher than Earth's. A datum shift or general
  thickening moves the wrong part of the distribution. Compare at matched thickness on common 1° support, since
  CRUST1.0 gives one column per 1° cell.
- **Sorting by a second noisy estimate attenuates the slope** (pass 122, journal 174 §3). To test whether a
  residual trend against CRUST1.0's thickness is made by sorting on CRUST1.0's error, regress the residual on an
  independent estimate, then divide by λ = cov(CRUST1.0, independent) / var(independent). Without that, a true
  slope error reads as R ≈ λ (0.4–0.9 on the Moho sets here), not 1. λ assumes classical error; kriged maps
  (Szwillus) are smoothed, not noisy. Elevation-cut cells flatten the observed slope: read all elevations beside
  them. The USGS US–Canada Moho composite is depth below the surface (its metadata).
- **The model's law is the flexed one** (pass 123, journal 175). `surface.elevation` puts thickened crust, the
  densified root and dry sediment on a Te 30 km plate (flexural parameter 67 km); only thinned crust, the lithosphere
  term and the field are local. A top load narrower than a few flexural parameters keeps most of its thickness as height,
  so the flexed law is steeper and wider than local Airy (IQR on Earth's columns 1,450 against 985 m; observed 655).
  p5c's local reading is not the model's law. Check a flexed column with an exact Airy "plate" (deflection = load / ρ),
  not a thin Te at the same lmax (the grid cannot resolve a thin plate's degrees).
- **A static column finding does not carry into the running model unchanged** (pass 124, journal 177). On Earth's
  frozen columns the plate widens the height spread. In a run, local Airy lowers the belts, erosion falls by two thirds,
  the crust thickens and the land's middle rises (seed 1033). Erosion, the collapse flow and the plate were fitted
  together: read an elevation-rule arm with its erosion feedback, on a full-length run.
- **An area deficit does not name its sink** (pass 161, journal 221). The model's lack of crust ≥ 65 km sat right at
  the 65 km foundering depth, but moving the depth to 72 km made no 70 km crust: flow and erosion cap thickening
  first. Before an arm moves a bound, check that the bound is reached (book the column's terms at the thick nodes).
  Likewise, standing thick crust higher (uniform density) made less of it: it wears and flows away faster.
- **Vary only the dynamic field's random remainder before attributing a basin** (journal 222, G4). 80.7% of the field's
  target power is random, and zeroing the field switches land and water over ~10% of the globe. Before reading a
  lowland or basin's history as tectonic, redraw only that remainder (slabs, hotspots and the start held fixed) and
  check whether the basin survives.
- **Thick crust at a step's read is not thick crust at the snapshot** (pass 162, journal 223). The collision volume
  enters the plate rasters at the end of a step, and the next step's flow removes most of it within that step (time
  constant ~1 Myr above 65 km). So crust ≥ 65 km at the read (0.44 Mkm²) is more than twice the snapshot's (0.18).
  Say which one a number is.
- **Book a step's stage by the world's change around the call, not by its return value** (pass 162). `_rift` fills
  opened gaps in `world['thick']` in place, `_sediment_basins_to_continent` thickens converted nodes in place, and
  `crust_flow.flow` changes its input array. Copy before the call, and check that the stage sum reproduces the world.
- **Tests and probes wrap `PlateSim` methods with their old signatures** (pass 163). `test_rift_area` and pass 162's
  `belt_budget.py` replace `_update_rasters` with a four-argument wrapper, so a new argument broke them. Pass a new
  argument only when its option is on (`**({} if x is None else {'x': x})`), and run the full suite, not only the new
  tests, before a pre-check.
- **Carry hightail with `PLANET_SEEDS` on a pre-check** (pass 163): `precheck-p161-thick/hightail.py` reads the
  development seeds by default and prints nan for a run on 1056.
- **Run the sampling and product checks in the same pass as the first attribution** (journal 222, G6): passes
  157–160 took four passes to rule out selection and a single-product reading.
- **Never substitute patchwork thickness under a flexed plate** (pass 123, journal 175 §3 Q4). Independent points put
  into isolated cells of CRUST1.0's field become narrow loads the plate holds up at nearly their full extra thickness
  (D −2,142 m on the points against +628 locally). Substitute continuous maps over whole regions, or read locally.
- **Docked arc crust can land on one or two nodes** (pass 138, journal 195). `spread_to_band` normalizes each trench
  node's docked volume over that node's oceanic band; a band cut to the trench node itself (staircase trench) or of two
  nodes takes the whole volume (+168 km and +29 km in one step). Routing to band-owning trench nodes ('owner', off)
  fixes the first and can make the second worse by funnelling (+78 km). Measure it per step (`precheck-p138-spike/
  dockgain.py`), not with the snapshot spike census: snapshot spikes are mostly lone sub-sea continental specks.
  Since pass 139 the runs book it (`stats.json` `present.dock_stats`; `precheck-p139-dock/dock_stats.py`).
- **A plate's trench is not one line** (pass 139, journal 196): a plate's trench nodes come in 11–35 separate pieces,
  and one-node specks of a plate act as trench nodes. A rule that walks "along the trench" stops at a piece's end;
  walk over the plate's nodes, and let a speck reach across plates. Replay the worst real steps before sweeping.
- **Nearest-node ownership aliases under tangential slip** (pass 140, journal 197): two plates sliding past each other
  on an oblique boundary leave ~4–5 km² of gap (age-zero crust) and as much overlap per km of boundary per step,
  almost whatever the slip; a grid-aligned boundary shows none, so test on oblique orientations. A rotated grid's
  forward and backward nearest maps differ, so even co-rotating plates consume a little at their boundary.
- **Waiting on a sweep** (pass 139): name the exact sweep folder, test the file pattern against a real file, and exit
  on failure and silence as well as success (a traceback in `reviews/*.txt`; no writes for 30 min; reviews quiet for
  15 min; a time limit). A probe that crashes stops the `.cmd` before its confirmation call, and `FAILED` shows only
  in the Terminal tab. `run_sweep` nests the run summary under `stats.json` `present`.
- **Medians at 0 Myr and means over a window answer different questions.** The reviews report six-seed medians at
  0 Myr; STATE and `geography` report six-seed means over −40 … 0 Myr. Don't compare the two directly.

## Later stages (recorded 27 Nov, journal 151 §6; not worked on while the plates are)

- **Ice belongs to the climate stage** (user, 5 Dec; journal 198 §5). The plate and landscape stages are judged
  against ETOPO's bed elevation (the file named `etopo_2022_30s_surface.tif` is the bed), ice sheets left out by region.
  When climate simulates ice, compare the planet's ice surface with ETOPO's surface file (not downloaded yet) there.
- **The meso's procedural terrain has lost its statistics** (journal 198 §5): `data/synthetic_map_stats.json`, read by
  `planet_meso.procedural.stats()` and hashed into the random-terrain fingerprint, was deleted on 4 Dec and cannot be
  recovered. Before the meso stage runs again, rebuild those statistics from a stated source or replace the procedural
  path; cached random-terrain fingerprints will change either way.

- The landscape removes most of the high ground the forcing supports (seed 1001: places above 3 km on the parent go to
  4,448 m with forcing alone and 638 m finished). Judge it on matched locations, not on a percentile: the percentile
  mixes in where the high ground went.
- The landscape applies the *present* erodibility map through its whole 30 Myr window (`scripts/run_planet_landscape.py`).
  The zero-age contract is right; applying today's activity retroactively is a separate assumption.
- On Earth the archived one-step law overpredicts cosmogenic basin denudation 11.4× (median; 8.4× without the slope
  cap). Different averaging times and repeated regional samples: this tests the initial tendency, not a steady-state
  law.
- Meso: Earth-input and planet-input power ratios do not split the planet's gap between causes (journal 146's "about
  half" corrected).

## Queued corrections (STATE §5 as of pass 110, unchanged)

From the independent review; do them with the next audit update or when the tool is next touched:
- The audit's labels. The 3.3× becomes raw / normalized / applied at the same degrees and loading. 'earth_corr''s share
  is a clipped squared correlation with this solver's reconstruction (model-dependent). The normal-ocean age curve is
  regressed on ETOPO minus the model's own terms. Rollback 9 mm/yr is a frame-specific mean, chosen by the regime
  split. GSRM's 290 km half-width is used as a pinning distance. `rift_traction` is normalized by topographic power.
  Holdt 2022 uses 3,777 continental points.
- `cont_spectrum.py` and `earth_cont_corr.py` add `sedthk` to `crsthk` (CRUST1.0's `crsthk` is already total).
- `planet_cont_corr.py`'s "se over runs" treats one trajectory's epochs as independent.
- `three_factor.py` apportions without a water re-solve (descriptive only).
- ETOPO: confirm the local `surface` raster's product identity (it reads sub-ice bed). The Earth JSON's land
  percentiles are unweighted.
- `plate_texture` qualifies windows at ≥ 98% land: report the qualifying area with every texture score.
- The coast reviews and the repeat step of a one-arm sweep (§6).
- From the 27 Nov review, for the audit: `crust_density_rule` 'pressure' treats densification as equilibrium through
  the whole lower-crust share (an upper bound); label it so beside `eclogite_rule` 'foundering' (65 km, τ 10 Myr).

Small items (older): why the thick tail and export fall with the marine term off (pass 98, not read); `crust_budget`
could book the series' crust ledger as its own terms; the start's craton age draws by seed; pelagic rain uniform; D's
slab mass reads GDH1; freeze-run stripes and endorheic basins; the torque law's forces 1.27× too large; a split plate
can run 3 cm/yr above the ceiling for ~10 Myr; the shelf law's κ is band-picked; the graded shelf is assumed; total
sediment 507 Mkm³ against Earth's 512 (the far floor short, the drowned continent over). Run speed (journal 133 §4):
the per-plate nearest-node lookups and running the tests alongside the runs are left as options.
