# Project map (planet layer work; layout as of 29 Oct 2026, phase B of the migration)

This is the `Planetary_Diffusion` repository (split from `Infinite_Diffusion` on 29 Oct 2026; records in
`docs/planet-layer/journal/60_2026-10-29_repo-split.md` and `61_2026-10-29_packages.md`). It has one installable
package per stage under `packages/` and no link to the original generator: `planet_grid.cube` and
`planet_meso.procedural` are copies of the generator's modules. The generator (`planet_diffusion`, Terrain Diffusion
on a sphere) stays in `E:\projects\Infinite_Diffusion`, is not installed here, and gets no planet work.

A quick orientation for a new chat. Read with `docs/planet-layer/STATE.md` (what is running, the model, the
scorecard, next steps), `CLAUDE.md` at the root (working rules; since 26 Nov, journal 149), `docs/planet-layer/gotchas.md`
(traps found so far), `docs/planet-parameter-audit.md` (which values
are measured, assumed or fitted) and `docs/planet-layer/decisions.md` (what was adopted or rejected). The history is
in `docs/planet-layer/journal/` (one file per pass); the old single plan doc `planet-layer-plan.md` (deleted 30 Oct) was `design-2026-10-17.md` + journal 01–58
(code comments and `.cmd` headers cite its passes: "Nth pass" = `journal/*_pass-NN.md`). The root `README.md` introduces this repository; the original generator's README is in `..\Infinite_Diffusion`.

## The chain

```
P  plate layer      planet_tectonics (sim.py)     cube n=217 (46 km), 1 Myr steps, 250 Myr from a supercontinent
        |  snapshots: docs/contracts/plate-snapshots.md
        v
L  landscape stage  planet_landscape (coupling +  cube n=868 (11.53 km), 50 kyr steps, last 30 Myr,
                    graph_landscape)              present-day geometry with parcel histories
        v
H  hand-off         docs/contracts/handoff-23km.md  exact area mean onto the meso's 23.04 km cells (scripts.planet_meso_check)
        v
M  meso             planet_meso (planet_tiled.py)  diffusion model 23 km -> 2.88 km, outputs/meso/detail-ft/step10000-passed.pt
```
Environment: `.venv` (Python 3.12; numpy, numba, ducc0, matplotlib; no scipy). pyGPlates 1.0.0 installed 5 Dec
(user) for Earth reconstruction probes only (Müller et al. 2019 in `data/Muller2019/`); planet code does not import it.

Direction (user, 23 Oct): realism. Values come from Earth measurements or mechanism, never from fitting the planet's
output to a band; any system may be changed if it moves toward realism.

## Code (`packages/<name>/src/<import name>/`)

| Package | What it holds |
|---|---|
| `planet_grid` | `cube` (the generator's shared-node cube, copied without `conditioning`), `contour` (smoothed marching-squares contour lengths of plate boundaries, per plate and by node flag; pass 154), `sphere_graph` (`CubeSphere`, unique nodes), `sphere_flexure` (spherical-harmonic flexure, ducc0), `fields` (lookups, random fields), `constants` (g, densities), `jit` (numba's `njit` / `prange` or a pure-Python fallback; `set_threads`, the parallel kernels' threads from the run's `threads`, journal 154), `paths` (`DATA`, `OUTPUTS` from `PLANET_DATA` / `PLANET_OUTPUTS`, default `./data`, `./outputs`) |
| `planet_tectonics` | the plate layer. `params` (`PARAMS`: every tunable with source and history; the working baseline since 29 Oct), `breakup` (K: Earth's rifted-margin production since 250 Ma, for `split_rule` 'earth'; pass 65), `sim` (`PlateSim`, assembled from mixins by mechanism: `start`, `composition`, `crust`, `surface`, `motion`, `events`), `plate` (`Plate`), kernels `isostasy`, `graphops`, `crust_kernels`, `boundaries`, `lithosphere` (C: thermal age, Earth table, elevation term; pass 56), `crust_flow` (the crust's lateral flow from a steady geotherm and laboratory flow laws, `crust_flow_rule` 'channel' / 'sheet' / 'rey'; pass 84); `plates` re-exports all of it (`from planet_tectonics.plates import PlateSim, PARAMS`); `mantle` (dynamic topography, hotspots, LIPs), `mantle_flow` (D, pass 46: propagator flow kernels, spherical-harmonic helpers, the slab record, α(z); `dyn_rule` slabs; geoid kernels and a self-gravitating bound, pass 50; the slab's thermodynamic mass factor `THERMO_F` / `thermo_ratio`, `slab_alpha` 'thermo', pass 51, its generator in `outputs/planet-calibration/precheck-p51-mass/`), `shelf` (wave-base planation, cliff retreat) |
| `planet_landscape` | `graph_landscape` (routing, Yuan erosion–deposition, lakes, marine sediment, fill-and-spill, diffusion; `GraphLandscape`), `coupling` (parcel back-trace through plate snapshots, forcing, erodibility), `landscape_evolution` (the original regional model; its `DEFAULTS` are used at both grids), `tectonic_templates` (regional test bed) |
| `planet_meso` | the meso (formerly `toy_meso`): `planet_tiled` (whole-planet tiles), `detail` / `finetune_detail`, `train`, `build_dataset`, `gui`; `procedural` + `data/synthetic_map_stats.json` (copied from the generator), `structure` (encode / decode / blur / conservative resample, copied from `terrain_structure`) |
| `planet_earth` | Earth readers on the grids: `reference` (ETOPO), `sediment` (GlobSed), `seafloor_age` (Seton 2020), `deformation` (GSRM), `bird` (Bird 2003 boundaries, orogens), `crust1`; `manifest` (every dataset's source, DOI, files and checksums: `python -m planet_earth.manifest`) |
| `planet_reviews` | every review and probe (`crust_review` with `LEGACY_DEFAULTS`, `margin_width`, `crust_budget`, `plate_pieces_review`, `trench_origin`, `dynamic_topography` (D's P-a … P-e; the measured field's M-a … M-e, pass 58), `mantle_flow_earth` (D's Earth reference E1 / E2), ...), `elevation_shading` (65,536-level colours), `arrangement_metrics` (needs torch), `hypsometry` |
| `planet_climate` | empty; contract draft in `docs/contracts/climate.md` |
| `tests/` | one flat folder; `conftest.py` puts every `packages/*/src` on the path |
| `docs/contracts/` | what each stage writes and the next reads (public); change a contract before changing a stage's outputs |

## Scripts (`python -m scripts.<name>`)

Runs and sweeps live in `scripts/`. Reviews and Earth references live in `planet_reviews` / `planet_earth`; their
old `scripts.<name>` commands still work as thin wrappers (`python -m planet_reviews.<name>` is the same).

| Stage | Script | Purpose |
|---|---|---|
| P | `simulate_plates` | one plate run (`--seeds`, `--param KEY=VALUE`) |
| P | `run_sweep` | The [regular sweep entry point](../CLAUDE.md#plate-sweep-workflow). It runs `PLANET_TESTS`, `sweep_plates`, and `REVIEWS` under one progress line. Tests use eight pytest-xdist workers at two Numba threads each, with serial fallback. Reviews use the exact sweep path and two workers by default (`--review-workers 1` for serial). Timings go to `timings.jsonl` and `reviews/timings.txt`. Review exit codes go to `reviews/status.json`. Use `--control`, `--identity` and `--borrow-control` with a matching reference. |
| P | `sweep_plates` | sweeps (`--grid K=V1,V2`, `--grid K1,K2=A1:A2,B1:B2`, `--rule shelf`, `--save-every` default 5 since pass 48: a winner rerun with `simulate_plates` feeds the landscape stage); scores texture, hypsometry, arrangement, budget, export flux; since pass 68 a progress line, each run's printout in `<arm>/seed<s>/run.log`, score tables in `<sweep>/summary.txt`, run times to `timings.jsonl`; `--borrow NAME=FOLDER` / `--check-seeds` (journal 135: a combination's runs taken from an earlier arm after its check seeds compare identical; `<NAME>/borrowed.txt`, `borrowed.json`) |
| P review | `crust_review` | continental area and thickness distribution vs CRUST1.0, label-free (total ≥ 20 km on both sides; flag reading beside) (`--latest`) |
| P review | `geography` | the target's geography against ETOPO on the same grid (journal 149; pass 107's definitions): land, one-cell holes and islands, land–water crossings, dry four-ring land, low flat interior, land below 200 m, far land and its low share; since 27 Nov (journal 151) far land and its low share measured from the main water body only (`far300_sea`, `low_far300_sea`), water 0–200 m deep (`shelf200`) and the shore step (`coast_step`); since 28 Nov (journal 170) every measure also under the marine-water reading (`marine_surface`: inland depressions spilling above sea level read at their spill level, Earth and planet alike; JSON keys `end_marine`, `window_marine`, `earth_marine`), printed after the raw table; endpoint and window, paired against the control; arms or a sweep folder with `--control` (in `run_sweep.REVIEWS`) |
| P review | `coast_profile` | land elevation by distance inland (0–50 … > 1200 km) vs ETOPO and CRUST1.0: the rise and the lowland share beyond 300 km (the dome test, pass 54) |
| P review | `coast_budget` | by the same bands: z on the datum, crust, sediment, the planet's Airy line, z − Airy and the lithosphere age; C1, the coast-to-interior fall of z − Airy (Earth −773 m; band 0.5–1.5×), and C1 without the planet's dynamic topography (reported) (pass 56). Since pass 58 Earth is read on full-land 1° cells (C1 −524 m; all land −773 printed beside it), and C's term guard (coast → interior within 0.5–1.5 × Earth's same-law −238 m) is printed for runs with `lithosphere` 'thermal_age' |
| P review | `margin_width` | passive margin width and inland thickness profile vs CRUST1.0 at 1°, label-free (`--latest`) |
| Earth ref | `earth_deformation` | GSRM v2.1 strain rates on n = 217 vs Bird's orogens; the measured deforming-crust threshold (3.5 nanostrain/yr) |
| Earth ref | `earth_lithosphere_residual` | CRUST1.0 column Airy (type layer densities) vs ETOPO: the mantle lithosphere's part of elevation by thickness, crust type, inside / outside Bird's orogens (item C reference, thirty-fourth pass) |
| P review | `interior_probe` | provenance of interior and thick crust (start / collided / new), young-orogen and deforming land vs Bird's orogens; `--earth` adds CRUST1.0 by type group |
| P review | `margin_cross_section` | passive margins on both sides of the edge, label-free (total ≥ 20 km = CRUST1.0's continent) vs Earth |
| P review | `boundary_lengths` | true plate-boundary line lengths by type vs Bird 2003 (subduction split continental / intra-oceanic) |
| P review | `crust_budget` | item B: water below the datum, deep floor, volume, area tests; every ledger in km³/yr (whole run, last 40 Myr) vs Scholl & von Huene 2009; island-arc stock and trench arrivals (from the stats series' `trench_arrivals` since pass 48; older runs from the 1 Myr snapshots); per-km rates (thirty-fifth pass) |
| P review | `tools/arc_growth_probe.py` (not a module) | B-d2 (fortieth pass): rebuilds the trench-flux band terms on snapshots and compares them with the contour-typed consumption |
| P review | `tools/io_rule_probe.py` (not a module) | forty-second pass: the planet's intra-oceanic trench by Earth's counting rule (oceanic crust at 100 and 200 km on both sides) beside T2's 0.75 cell |
| P review | `tools/local_slab_probe.py`, `tools/trench_pair_origin.py` (not modules) | forty-second pass: cumulative convergence of the subduction zone at each place (1 Myr snapshots), and the window's trench by plate-pair origin and age since the pair began converging |
| P probe | `tools/slab_paired_probe.py` (not a module) | forty-second pass: one control run copied at start times and continued as control / pair polarity / pair + slab rule on the same states (paired differences) |
| P run (old bridge, unused since 26 Nov) | `tools/device_runs/chunk_run.py`, `simpickle.py` | full n = 217 runs in the device shell, pickled between 180 s calls (pre-checks; trajectories differ from Windows) |
| docs (unused since 26 Nov: no Project mirror) | `tools/device_runs/mirror_split.py <doc>` | splits a big doc into Project-mirror parts at `## ` headings (`outputs/mirror/<stem>-<k>.md`, ≤ 30 KB; refuses lines over 1,900 characters); the audit (pass 94) and this map (pass 95) are mirrored this way |
| P review | `trench_origin` | item B-b: boundary geometry (shape ratio, detached plate pieces), ocean–ocean boundary and intra-oceanic trench, rates, ridge production and consumption, speeds vs the `_driving` law and Earth's plates, trench by plate pair; Earth from Bird's PB2002_steps + CRUST1.0 types (thirty-sixth pass) |
| P review | `planet_reviews.margin_wedge` | the sediment route's tests S1–S4 (ocean-floor sediment, share beyond 1,000 km, sediment within 150 km of trenches, subducted per km of trench) against Earth on n = 217, the booked wedge / deep-fill volumes, label-free area / volume / crust < 30 km, sea level, deep floor, the floor seaward of passive edges against Earth's profile; no ETOPO needed (pass 61) |
| P review | `planet_reviews.rift_production` | rifted-margin production by 10 Myr against Earth's since 250 Ma (continent beside floor ≤ 10 Myr old, > 300 km from subduction; K, pass 65); since pass 149 also each margin once (first readings: a node carried back 10 Myr with its plate's Q that was not then beside young floor) against `breakup.EARTH_RIFT_PRODUCTION_FIRST` |
| P review | `planet_reviews.passive_survival` | passive margins' survival: `PassiveRecorder` runs in every `simulate_plates` run (stats `passive_record`, output only); the review prints lifespan (passive edge / edge ending per Myr) against Bradley 2008 (130–181 Myr) and what ends it (subduction, collision, ridge, closed, lost; pass 66); since pass 67 also `RiftRecorder` (stats `rift_record`): young rifted margin (edge beside a ridge and floor < 10 Myr) carried until it becomes passive or ends, printed as the share that becomes passive, its fates and time to passive; since pass 90 the stock and the ends by birth type (start / rifted / converted) and their lifespans |
| P review | `ocean_sediment_probe` | item B-c: ocean-floor sediment stock by distance to trenches / continents / floor age vs GlobSed, and where it arrives (last 40 Myr, following the plates) (thirty-sixth pass) |
| Earth ref | `earth_sediment` | GlobSed v3 (ASCII grid, numpy only) on the cube grid: `outputs/planet-reference/globsed-n217.npz` |
| P review | `plate_pieces_review` | item B-b's tests: detached area every step, intra-oceanic and continental-side trench, ridge production and length (0 Myr and the −100…0 Myr window, against the control), plate count and sizes vs Bird, ocean-floor age vs Seton et al. 2020 (thirty-seventh pass); the start's S1 / S2 at −240 Myr (`--control` names the control; thirty-eighth pass) |
| Earth ref | `earth_seafloor_age` | Seton et al. 2020 age grid (`data/EarthByte`, the CDF1 `.grd` read with numpy): production, age distribution, GlobSed by floor age: `outputs/planet-reference/earth-seafloor-age-n217.npz` / `.json` |
| P review | `plate_speeds` | plate RMS speeds in a no-net-rotation frame vs Bird 2003 |
| Earth ref | `planet_reviews.force_balance_earth` (`python -m planet_reviews.force_balance_earth`) | forty-third pass: the torque-balance force law on Bird's 52 plates (rasterised on n = 217, cached `outputs/planet-reference/earth-plates-n217.npz`), fitted to Earth's motions inside literature ranges; tests T-a … T-e; the length law scored beside; `evaluate_params` scores PARAMS |
| P review | `trench_pairs` | forty-fourth pass: ocean–ocean convergence plate pair by plate pair vs Earth (Bird SUB io + OCB): closing rate, ρ = \|Δv\| / max \|v\| (NNR), floor age on both sides, the pair's lineage from `stats.json`'s event list, since when the pair has had trench; ρ for every boundary class and C(d) of different plates' motions, Earth and planet |
| P review | `tools/trench_pairs_null_coherence.py`, `tools/trench_pairs_null_rho.py`, `tools/trench_pairs_earth_laws.py` (not modules) | forty-fourth pass: the random-direction nulls for C(d) and ρ, and the force laws (torque, lengths) on Earth's plates scored by the same measures |
| P probe | `tools/traction_paired_probe.py` (not a module) | forty-sixth pass, P-h: a `dyn_rule` slabs + torque run copied at start times and continued without / with `basal_traction`; C(d) < 2,000 km, T2, plates (`--param slab_alpha=depth`) |
| P probe | `tools/torque_paired_probe.py` (not a module) | forty-third pass: one control run copied at start times and continued under `force_law` lengths / torque (`--gate`: torque + slab gate) on the same states; use `--starts=-200,-150` (the minus sign) |
| P review | `plate_texture` | 46 km relief, band power and arrangement vs ETOPO |
| L | `run_planet_landscape` | the 11.53 km run (`--plates sweep` / `latest` / folder, `--seed`, `--theta`; `--forcing <folder>` reuses another run's forcing, read only, refused if built for another plate run; `--age-rule plate` (default since pass 105) / `legacy` (the old orogeny-age defect, replays only)) |
| L | `calibrate_landscape_theta`, `theta_seeds_review` | θ calibration (fitted; to be replaced, see audit) |
| L review | `shelf_review` | final bands on 11.53 km runs (p70, drowned crust, land p25, lowland plains, land) |
| H/M | `planet_meso_check` | 23 km hand-off and meso on planet vs Earth windows (GPU) |
| laws | `erosion_law_check` | each erosion law on Earth's surface vs OCTOPUS ¹⁰Be basin rates (`--grid 217` / `868`) |
| Earth | `earth_reference` | ETOPO averaged onto the cube grids (`outputs/planet-reference/earth-n217.npz`, `-n868.npz`) |
| tool | `tools/compare_runs.py` | identity check of two runs on what both have (snapshots, fields, stats values; verdict on shared values, one-side-only items listed apart, pass 48; `--ignore` skips fields) |
| tool | `render_surface` | an elevation map of one surface (topography colours, NW hillshade, colour bar) at the model's native resolution (one pixel per node at the equator, nearest-node values, nothing interpolated), written beside the source: a snapshot, a seed folder (`--time`, default 0), an arm or sweep folder (each arm's first seed) or a landscape run; `--all-nodes` (1.5× pixel grid, every node drawn), `--boundaries` (journals 127–128; `Render Surface.cmd`) |
| tool | `tools/max_elevation.py` | highest node over every saved snapshot per seed, and the no-towers verdict (veto V5, limit 8,850 m; pass 64) |

The `.cmd` files in the project root chain these for the user (double-click): tests, the sweep, then the reviews into
`<sweep>/reviews/`; each one's header states its decision rule and the pass that wrote it. They are the owner's
working scripts: they live on the user's disk only and are not published (`.gitignore`: `*.cmd`, as is
`migration/`). The newest one is the template for the next; journal entries name the one that decided each sweep.

## Data (`data/`, or `PLANET_DATA`; checksums: `python -m planet_earth.manifest`)

| Folder | Use |
|---|---|
| `etopo_2022_30s_surface.tif` | Earth's surface; averaged onto the grids by `earth_reference`; the 2.88 km meso data set |
| `etopo_10m.tif` | ETOPO 2022 at 10′ (from the generator's `upstream/data/global`): the old 20 km toy data set |
| `tectonicplates-master/` | Bird 2003: plates, boundaries, poles, orogens (orogen zones = Earth's young belts for erodibility) |
| `octopus/crn_int_basins.json` | OCTOPUS v2.3 ¹⁰Be basin-averaged erosion rates (5,376 basins, polygons, EPSG:4326) |
| `crust1/` | CRUST1.0 thickness, sediment, crust types; summary `crust1-continental-summary.json`; the full eight-layer model (`crust1.0/crust1.bnds`, `.rho`, `.vp`, `.vs`; journal 176) |
| `EarthByte/` | Seton et al. 2020 ocean-floor age and spreading grids (`Grids/`: `age.2020.1.GTS2012.2m.grd` is classic netCDF, read by `scripts.earth_seafloor_age`; the `.nc` files are netCDF-4 / HDF5) and the Müller et al. 2019 rotation / isochron / ridge feature files (`FeatureData/`, GPlates `.rot` / `.gpml`, not read yet) |
| `GlobSed/` | GlobSed total sediment thickness (Straume et al. 2019): `V3/GlobSed_package3/ArcGIS_ascii/globsed-v3.asc` (read by `scripts.earth_sediment`; the `.nc` files are HDF5) |
| `RiverATLAS_Data_v10_shp/` | drainage validation (not used yet) |
| `Terrain Ruggedness Index/` | 1 km ruggedness (possible meso detail target; low priority) |
| `Scotese_Wright_2018_.../` | paleo-DEMs (earlier work) |
| `ScoteseAtlas208/` | PALEOMAP rotations and static outlines for [Earth Start relief registration](#earth-start-relief-registration). |
| `historical_geoid/` | [Historical gravity references](planet-layer/journal/321_2026-12-18_geoid-data.md). Frasson MF0 model geoids over 250 Myr, Antarctic geoid history, paleomagnetic pole paths and geological flooding constraints. Fetch with `python -m scripts.fetch_geoid_history` and prepare with `python -m scripts.geoid_history`. |
| `mantle/` | `vd2020_sph_coeff_high_accuracy_spot.dat` (pass 58: Valentine & Davies 2020's residual-topography coefficients, the source of `dyn_rule` 'measured'). D's Earth inputs (pass 45): SMEAN2 and S40RTS tomography (dlnVs %, degree 31, Becker & Boschi format) and the `sh08` radial viscosity, from SEATREE on GitHub; EGM2008's non-hydrostatic geoid to degree 31 with the Chambat and Nakiboglu hydrostatic corrections (pass 50; profiles judged on Earth in `outputs/planet-calibration/precheck-p50-geoid/`; the slab's mass judged on Earth in `precheck-p51-mass/`); source and md5 in `SOURCE.txt` |
| `residual_topography/` | Holdt et al. 2022 residual depth / topography (Mendeley 10.17632/f79bw527cg.1, the user's download, 31 Oct): oceanic and continental 1° measurements, the authors' spherical-harmonic fits, an age grid; for D's E3 test where the observation is measured (pass 52: `outputs/planet-calibration/precheck-p52-points/`); source, contents and md5 in `SOURCE.txt` |
| `Muller2019/` | Müller et al. 2019 plate model (v3.0 = v2.02, used; v2.0 Updated, kept) and its 251 paleo-age grids (0–250 Ma, 0.1°): E3, Earth's subduction history through D (pass 49; scripts in `outputs/planet-calibration/precheck-p49-e3/`); source and md5 in `SOURCE.txt` |

## Outputs (`outputs/`, or `PLANET_OUTPUTS`)

| Folder | Contents |
|---|---|
| `planet-calibration/sweep-<time>/` | sweeps: `results.json` (`table`, `chosen`, `chosen_dir`), `sweep.json` (parameters shared by all combinations; since 24 Oct `<combo>` names only the parameters that differ, e.g. `rift_rule-pure_shear`, or `combo-01`..; full set in `<combo>/params.json`), `<combo>/seed<s>/` with `stats.json` (ledger in `present.erosion_totals_km3`, time `series`) and `snapshots/t<time>.npz` + `-plates.json` |
| `planet-calibration/timings.jsonl` | every sweep step's time (tests, each run, the sweep, each review, the whole; since pass 68, seeded from the last three sweeps): the predictions' source (`scripts.progress.predict`) |
| `planet-calibration/sweep-<time>/reviews/` | per-review output and any review JSON, `pytest.txt`, `status.json` with review exit codes, and `timings.txt` with actual times by phase |
| `cache/crust-flow/` | persisted rheology tables reused by workers under this output root |
| `planet-landscape/` | 11.53 km runs: `present.npz`, `stats.json`, `preview.png`, cached `forcing/` |
| `planet-meso-check/<time>/` | meso check: `results.json`, `windows.npz`, pictures |
| `review-astra/` | `2026-11-27/`: the second independent review's probes (journal 151; run from the project root): `spatial.py` / `interiors.py` (the review's 0 Myr measures, water connectivity, elevation at matched 1° thickness), `replay.py` (the n = 868 forcing-only endpoint), `erosion.py` / `basin_terms.py` (the landscape law on OCTOPUS basins, term by term), `plateau_history.py`, `remap_trace.py --seed --steps --out` (C's below-floor basement crossings by term; the user's 250-step run on seed 1001 is `remap_trace_1001_full.csv`), `first-read.md`. The independent review of 22 Nov (journal 141): `2026-11-review.md` (also `docs/review/`), `first-read.md`, probes (`terrain_probe.py`, `attribution_probe.py`, `checks.py`, `support_probe.py`, `coast_components.py`, `shore_source.py`, `maps.py`) and their tables; `long-checks.ps1`; `runs/<Check>-<id>/` (Repeat, Chain, LongSeed2) |
| `erosion-law-check/<grid>-<time>/` | erosion-law tests: `results.json`, `scatter.png` |
| `planet-reference/` | Earth on the grids and cached Earth metrics (`earth-plate-speeds-nnr.json`, textures) |
| `meso/` | meso data set (`dataset.npz`) and models (`detail-ft/step10000-passed.pt`) |
| `test-tmp/` | scratch and sync staging (safe to clean) |

The current control is the `therm_read-nearest` arm of `sweep-20261128-125543` for development seeds and
`sweep-20261128-134224` for confirmation seeds (pass 115). See the [plate sweep workflow](../CLAUDE.md#plate-sweep-workflow)
for the current command and borrowing rule. Read `results.json` and pass the exact sweep directory to standalone
reviews. The Repeatable Control `sweep-20261122-150810/combo-01` is the earlier baseline (journal 141).
The orogeny-age hand-off replay used `review-astra/runs/Chain-360f894f` (seed 1001, every-Myr snapshots over the last
40 Myr, landscape and meso). Long runs include `planet-plates/long-500-seed1001-20261122/seed1001` and
`review-astra/runs/LongSeed2-0ebaf05e/plates/seed1002`.

## Commands (PowerShell, project root)

```powershell
& '.\.venv\Scripts\python.exe' -m pip install -r requirements-dev.txt          # once: every package, editable
& '.\.venv\Scripts\python.exe' -m pytest -q tests                                  # all tests, meso included
& '.\.venv\Scripts\python.exe' -m scripts.run_sweep --help                         # regular sweep with PLANET_TESTS and reviews
& '.\.venv\Scripts\python.exe' -u -m scripts.simulate_plates --seeds 1001                 # PARAMS are the current model
& '.\.venv\Scripts\python.exe' -u -m planet_reviews.mantle_flow_earth                    # D's Earth reference (E1; --traction adds E2)
& '.\.venv\Scripts\python.exe' -u -m planet_reviews.dynamic_topography outputs\planet-calibration\<sweep>   # D's P-a ... P-e
& '.\.venv\Scripts\python.exe' -u -m scripts.sweep_plates --rule shelf --seeds 1001,1002,1003 --grid 'breakup_thick_m,rift_width_km=17500:0,10000:100' # simulation and scoring only
& '.\.venv\Scripts\python.exe' -u -m scripts.crust_review 'outputs\planet-calibration\sweep-20261127-192554' # use the intended sweep path
& '.\.venv\Scripts\python.exe' -u -m scripts.run_planet_landscape --plates sweep --seed 1001
& '.\.venv\Scripts\python.exe' -u -m scripts.shelf_review outputs\planet-landscape\<run1> outputs\planet-landscape\<run2> outputs\planet-landscape\<run3>
& '.\.venv\Scripts\python.exe' -u -m scripts.planet_meso_check --landscape outputs\planet-landscape\theta-20261022-214812-seed1001\theta5
.\'Collapse Flow Sweep.cmd'                                                            # item 1: collapse flow off / + volume source, 6 seeds (1 Nov)
.\'Lithosphere Age Sweep.cmd'                                                         # item 1: C (lithosphere thermal age) on the no-flow bases, 6 seeds (1 Nov)
.\'Measured Dynamic Topography Sweep.cmd'                                             # dyn_rule measured on the no-flow base, + C, and on PARAMS, 6 seeds (1 Nov, pass 58) → sweep-20261101-191306 (read pass 59)
.\'Collision Spread Sweep.cmd'                                                         # collision_spread earth + R on PARAMS and on the no-flow bundle, + measured field, 6 seeds (4 Nov, pass 64; vetoes V1-V5)
.\'Breakup History Sweep.cmd'                                                          # spread + R + shortening_match, K (split_rule earth), both, + measured field, + collapse at 60 km, 6 seeds (4 Nov, pass 65; vetoes V1-V5) → sweep-20261105-211423 (read pass 66)
.\'Start Breakup Sweep.cmd'                                                            # start_breakup whole, + coast, + forces, 6 seeds (6 Nov, pass 66; vetoes V1-V5 and S1) → sweep-20261106-211658 (read pass 67)
.\'Initiation Site Sweep.cmd'                                                          # init_site ocean x subduction_initiation convergence (B-d3), 6 seeds (6 Nov, pass 67; vetoes V1-V5, O1; read pass 68: ocean adopted)
.\'Craton Lithosphere Sweep.cmd'                                                       # lithosphere none x thermal_age (C) on today's PARAMS, 6 seeds (7 Nov, pass 68; vetoes V1-V5) → sweep-20261107-144712 (read pass 69: C adopted on V2′)
.\'Rift Speed Sweep.cmd'                                                               # rift_speed_cm_yr 0 x 3.5 (Earth's fast rift phase) on today's PARAMS, 6 seeds, + four edge probes (7 Nov, pass 70; vetoes V1-V5 with V2') → sweep-20261107-191259 (read pass 71: 3.5 adopted)
.\'Rift Line Sweep.cmd'                                                                # rift_line voronoi x weak (the split line in weak lithosphere: C's L and the belts) on today's PARAMS, 6 seeds, + nine edge / K probes incl. the window and piece probes (7 Nov, pass 71; vetoes V1-V5 with V2') → sweep-20261107-213619 (read pass 72: weak adopted)
.\'Pelagic Sweep.cmd'                                                                   # pelagic_m_myr 0 x 1.1 (Earth's far-ocean pelagic rate, grain) on today's PARAMS, 6 seeds, + open-ocean / edge / K probes (8 Nov, pass 74; vetoes V1-V5 with V2')
.\'Pelagic Probes.cmd'                                                                  # finishes the Pelagic Sweep: plate_pieces_review (stopped on a stale plate label, fixed) and its probes into sweep-20261108-150308\reviews (8 Nov, pass 75; no runs)
.\'Deep Crust Sweep.cmd'                                                                # crust_density_rule uniform x pressure (planet_tectonics.deep_crust) x crust_kappa_m2_yr 1000 x 0 (read only), 6 seeds, 24 runs + column_split per arm (8 Nov, pass 76; vetoes V1-V5 with V2')
.\'Collision Lithosphere Sweep.cmd'                                                     # collision_lithosphere reset x thicken on today's PARAMS, 6 seeds, 12 runs + lith_crust and column_split (8 Nov, pass 77; vetoes V1-V5 with V2') → sweep-20261109-204334 (read pass 79: thicken adopted)
.\'Lithosphere Frame Sweep.cmd'                                                        # lith_frame artemieva x lamb (C's L from Hoggard 2020 seismic lithosphere, Lamb's k) on today's PARAMS, 6 seeds, 12 runs + lith_crust2 and column_split (9 Nov, pass 80; vetoes V1-V5 with V2')
.\'LT Link Sweep.cmd'                                                                  # start_lithosphere distance x crust x belt_lithosphere reset x shorten (the lithosphere joined to its crust) on today's PARAMS, 6 seeds, 24 runs + lith_crust2, column_split, where_misfit, young_thick per arm (11 Nov, pass 81; vetoes V1-V5 with V2') → sweep-20261112-203456 (read pass 82: both adopted)
.\'Floor Depth Sweep.cmd'                                                              # ocean_depth_rule gdh1 x earth x earth_all (Earth's ocean floor by age, measured; earth_all read only) on pass 82's PARAMS, 6 seeds, 18 runs + lith_crust2 and three_factor, basin, continent, hyps, column_split per arm (13 Nov, pass 82; read pass 83: 'earth' adopted; vetoes V1-V5 with V2')
.\'Margin Rise Sweep.cmd'                                                              # margin_wedge False x True (S, the margin wedge: Earth's continental rise built in front of its source) on today's PARAMS, 6 seeds, 12 runs + lith_crust2, margin_wedge (S1-S4), three_factor, basin, continent, hyps, column_split per arm, sediment_where, sediment_by_height, wedge_room (13 Nov, pass 83; vetoes V1-V5 with V2')
.\'Thick Tail Sweep.cmd'                                                               # crust_flow_rule fitted x channel x sheet x rey (the crust's flow from its rheology in place of the fitted collapse kappa) on today's PARAMS, 6 seeds, 24 runs + lith_crust2, thick_tail, three_factor, basin, continent, hyps, column_split per arm, sediment_where, sediment_by_height (14 Nov, pass 84; vetoes V1-V5 with V2'; adoption rey > sheet > channel)
.\'Sediment Cover Sweep.cmd'                                                           # sediment_entrainment bedrock x cover (loose sediment entrained without bedrock's incision threshold) on today's PARAMS, 6 seeds, 12 runs + lith_crust2, thick_tail, three_factor, basin, continent, hyps, column_split per arm, sediment_where, sediment_by_height (15 Nov, pass 85; vetoes V1-V5 with V2'; adoption cover if every veto passes)
.\'Water Load Sweep.cmd'                                                               # water_load_rule parts (control) x column (one water decision per continental column; pass 94, journal 124)
.\'Rock Cover Sweep.cmd'                                                               # sediment_rock none (control) x burial (the old cover and sediment below 2 km are rock; pass 95, journal 126)
.\'Start Cover Sweep.cmd'                                                              # start_cover copula (control) x accommodation (the start's cover where its column has room; pass 96, journal 129) → sweep-20261120-212152 (read pass 97: accommodation adopted)
.\'Marine Diffusion Sweep.cmd'                                                         # marine_diffusion uniform (control) x none (the test bed's depth-blind Kd_marine off on the plate grid; pass 97, journal 130)
.\'Placed Field Sweep.cmd'                                                             # dyn_rule / flow_power measured / flow (control) x slabs / measured (the measured dynamic field placed by the slab record; pass 99, journal 132) → sweep-20261121-133838 (read pass 100: B adopted)
.\'Placed Share Sweep.cmd'                                                             # flow_placed all (control, borrowed from sweep-20261121-133838's dyn_rule-slabs_flow_power-measured) x earth_corr (the slab record places Earth's measured share of each degree, the rest plate-blind; pass 101, journal 136) + degree_split, trench_field, planet_pb
.\'Rift Traction Sweep.cmd'                                                            # rift_traction False (control, borrowed from sweep-20261121-185217's flow_placed-earth_corr) x True (the planet's own flow pulls on the plate in the split rule's forces; pass 103, journal 139) + drowned_far, plate_continent, planet_cont_corr, cont_spectrum, traction_read
.\'Repeatable Control.cmd'                                                             # today's model (rift_traction True), six seeds, no arm judged: the reference the next sweep borrows from; seed 1001 re-run into <sweep>\repeat and compared (reviews\repeat.txt; pass 104, journal 140)
.\'Long Diagnostic Run.cmd'                                                            # today's model, seed 1001, 500 Myr, snapshots every 10 Myr, read for drift (the user's diagnostic long run; pass 104)
.\'Age Handoff Replay.cmd'                                                            # the Chain run's plate history through the landscape and meso twice on its own forcing: --age-rule legacy (must repeat the Chain run) and plate (the fix); outputs\planet-landscape\age-replay-20261123\compare.txt (pass 105, journal 142; ~45 min)
.\'Remap Sweep.cmd'                                                                   # remap_rule nearest (borrowed control) / overlap, six seeds; geography.py and the Rift Traction Sweep's probes on every arm (pass 108, journal 145; read in pass 110: sweep-20261126-141105, overlap fails V3)
.\'Rift Area Sweep.cmd'                                                               # remap_rule, rift_area nearest, world (borrowed control) / overlap, plates, six seeds; geography.py and v3_split also read the Remap Sweep's overlap arm (pass 110, journal 148; read in pass 111: sweep-20261126-161947, C not adopted: V1 fails with C as the default)
.'Transfer Sweep.cmd'                                                                  # remap_rule, rift_area nearest, world (borrowed control on 1001-1006; run in full on 2001-2006) / overlap, plates with the repaired return; two run_sweep calls, development seeds read first; ocean_thin, v3_split, level_split, three_factor, continent, hyps on each (pass 112, journal 153; read: sweep-20261127-192554 / -195437, C adopted, its terrain prediction failed on the land fraction; the first launch sweep-20261127-173125-void)
.'Thermal Read Sweep.cmd'                                                              # therm_read remap (borrowed control, both seed sets) / nearest; two run_sweep calls, development seeds read first; ocean_thin, v3_split, v3_per_seed, column_pair, level_split, three_factor, continent, hyps on each (pass 114, journal 159)
.'Thick Local Precheck.cmd'                                                             # thickening_local_isostasy False (control) / True on seed 1037, full length; the pass 134 pre-check (sweep-20261202-202548)
.'Therm Water Sweep.cmd'                                                               # thermal_water_rule whole (borrowed from pass 132's references, both seed sets) / below; development then confirmation (pass 137, journal 194: sweep-20261203-200556 / -203845, not adopted, V5)
.'Dock Area Sweep.cmd'                                                                 # dock_spread,thermal_water_rule trench:whole (fresh, --identity, both seed sets) / area:whole / area:below; development, then 'confirm' (pass 139, journal 196: sweep-20261204-190046 / -202654, B adopted, C fails V3)
.'Ownership Sweep.cmd'                                                                 # claim_rule nearest (borrowed, --identity) / coverage; development, then 'confirm' (pass 141, journal 198: sweep-20261205-095321 / confirmation; B fails V3, not adopted)
.'Margin Keep Sweep.cmd'                                                               # claim_rule nearest (borrowed, --identity) / coverage with pass 142's fix; development, then 'confirm' (pass 142, journal 199: sweep-20261205-114035 / -121253; not adopted: holes and merges make crust)
.'Refill Spread Sweep.cmd'                                                             # claim_rule nearest (borrowed, --identity) / coverage with passes 142-143; development, then 'confirm' (pass 143, journal 200: sweep-20261205-132826 / -140206; not adopted: basement veto on seed 2006)
.'Basement Read Sweep.cmd'                                                             # claim_rule nearest (borrowed) / coverage re-swept under the corrected basement veto, with identity_B against pass 143's B; development, then 'confirm' (pass 145, journal 202: sweep-20261205-154055 / -161346; not adopted: seed 2006)
.'Rift Table Sweep.cmd'                                                                # rift_table all (borrowed from pass 139's references, both seed sets) / first; development, then confirmation (pass 149, journal 207: sweep-20261205-200937 / -204025, B adopted)
.'Boundary Length Sweep.cmd'                                                           # boundary_length nodes (borrowed from pass 149's references, both seed sets) / contour; development, then confirmation (pass 154, journal 212: sweep-20261205-214527 / -221525, B adopted)
.'Therm Below Sweep.cmd'                                                              # thermal_water_rule whole (borrowed from pass 154's references, both seed sets) / below; development, then confirmation; V3 read by precheck-p155-below/v3_band.py (pass 155, journal 214: sweep-20261206-130511 / -133501, B fails V5)
.'Merge Weld Sweep.cmd'                                                               # merge_weld,thermal_water_rule copy:whole (borrowed from pass 154's references) / shares:whole / shares:below; development, then confirmation (pass 156, journal 215)
.'Deep Root Sweep.cmd'                                                                # crust_density_rule pressure / uniform crossed with eclogite_thick_m 65000 / 72040 (control borrowed from pass 156's references, both seed sets); development, then confirmation; precheck-p161-thick/hightail.py on every arm (pass 161, journal 221)
.'Flow Geotherm Precheck.cmd'                                                         # flow_geotherm,crust_density_rule steady:pressure / transient:pressure / transient:uniform, full length on the unused seed 1056, controls run fresh (pass 163, journal 224)
.'Flow Geotherm Sweep.cmd'                                                            # the same three arms (control borrowed from pass 156's references, both seed sets); development, then confirmation; precheck-p161-thick/hightail.py on every arm (pass 163, journal 224)
.'Dock Spread Sweep.cmd'                                                               # dock_spread,thermal_water_rule trench:whole (borrowed, both seed sets) / owner:whole / owner:below; development then confirmation (pass 138, journal 195: sweep-20261203-215100 / -225200, not adopted)
.'Thick Local Sweep.cmd'                                                                # thickening_local_isostasy False (borrowed from pass 132's references, both seed sets) / True; two run_sweep calls, development read first (pass 124, journal 177; not run then, run in pass 134: sweep-20261202-204309 / -211448, not adopted, P4 failed)
.'Merge Hidden Sweep.cmd'                                                               # merge_hidden drop (borrowed control) / stack, development seeds 1001-1006; ocean_thin_net, v3_split, v3_per_seed, column_pair, level_split, three_factor, continent, hyps (pass 125, journal 178)
.'Isolated Hidden Sweep.cmd'                                                            # isolated_hidden consume (borrowed control) / keep, development seeds 1001-1006; the Merge Hidden Sweep's probes (pass 126, journal 179)
.'Kernel Units Precheck.cmd'                                                            # kernel_units surface (control) / column on seed 1036, full length; the pass 132 pre-check
.'Kernel Units Sweep.cmd'                                                               # kernel_units surface (borrowed control, both seed sets) / column; two run_sweep calls, development seeds read first; ocean_thin_net, v3_split, v3_per_seed, column_pair, level_split, three_factor, continent, hyps
.'Billion Year Run.cmd'                                                                 # seed 1001, 1,000 Myr on today's default, saved every 10 Myr; read with precheck-p116-long/read_long.py and book_long.py (pass 116, journal 162; outputs/planet-plates/long-1000-seed1001-20261128)
& 'E:\projects\Planetary_Diffusion\outputs\review-astra\long-checks.ps1' -Check Repeat     # seed 1001, 250 Myr, threads 2, compared with sweep-20261122-150810\combo-01\seed1001 (fields, plate tables, inventory); fresh folder outputs\review-astra\runs\Repeat-<id>
& 'E:\projects\Planetary_Diffusion\outputs\review-astra\long-checks.ps1' -Check Chain      # seed 1001 with every-Myr snapshots over the last 40 Myr, then run_planet_landscape and planet_meso_check (~1 h)
& 'E:\projects\Planetary_Diffusion\outputs\review-astra\long-checks.ps1' -Check LongSeed2  # seed 1002, 500 Myr, snapshots every 10 Myr (drift)
.\'Back Arc Sweep.cmd'                                                                 # backarc_extension : rollback_rule : rollback_mm_yr = False:fixed:17 (control) x True:fixed:17 x True:fixed:9 x True:lallemand:17 on today's PARAMS, 6 seeds, 24 runs + regime_split, thin_setting_planet, thin_where, lith_crust2, thick_tail, three_factor, basin, continent, hyps, column_split per arm, sediment_where, sediment_by_height, t3_origin (18 Nov, pass 92; vetoes V1-V5 with V2'; adoption by mechanism, of several the regime split nearest Earth's)
.\'Start Sediment Sweep.cmd'                                                           # start_sediment none (control) x continent x all on today's PARAMS, 6 seeds, 18 runs + lith_crust2, thick_tail, three_factor, basin, continent, hyps, column_split per arm, sediment_where, sediment_by_height, t3_origin (16 Nov, pass 89; vetoes V1-V5 with V2'; adoption all > continent) → sweep-20261117-195758 (read pass 90: all adopted)
.\'Arc Accretion Sweep.cmd'                                                            # trench_polarity / trench_flux / arc_accretion / arc_H_ocean_m: node/band/False/300 (control) x pair/band/False/300 x pair/consumed/True/300 (read only) x pair/consumed/True/1000 on today's PARAMS, 6 seeds, 24 runs + arc_dock_probe, lith_crust2, thick_tail, three_factor, basin, continent, hyps, column_split per arm, sediment_where, sediment_by_height (15 Nov, pass 87; vetoes V1-V5 with V2'; adoption D > B; ran 15-16 Nov, D adopted in pass 88)
.\'Force Line Sweep.cmd'                                                               # rift_line chord x force (the cut nearest failure: opening force over strength) on today's PARAMS, 6 seeds, + ten edge / K probes (8 Nov, pass 73; vetoes V1-V5 with V2') → sweep-20261108-124109 (read pass 74: force adopted)
.\'Chord Line Sweep.cmd'                                                               # rift_line weak x chord (the least-force cut through a continental nucleus) on today's PARAMS, 6 seeds, + ten edge / K probes incl. chord_events (8 Nov, pass 72; vetoes V1-V5 with V2') → sweep-20261108-092844 (read pass 73: chord adopted)
.\'Render Surface.cmd'                                                               # native-resolution elevation map: drag a seed / arm / sweep folder, snapshot or landscape run onto it; double-click = newest sweep at 0 Myr (journals 127-128)
.\'Freeze And Look.cmd'                                                                # whole chain, seed 1001, today's baseline (31 Oct)
& '.\.venv\Scripts\python.exe' -u -m scripts.erosion_law_check --grid 217
& '.\.venv\Scripts\python.exe' -m scripts.boundary_lengths outputs\planet-calibration\sweep-20261022-194148\breakup_thick_m-17500_erosion_theta-6\seed1001\snapshots\t+0000.0.npz
& '.\.venv\Scripts\python.exe' -m scripts.plate_speeds outputs\planet-calibration\sweep-20261022-194148\breakup_thick_m-17500_erosion_theta-6\seed1001\snapshots\t+0000.0.npz
```

(`<run1>` etc. stand for real folder names; give the user complete paths.)

## Settings

The current model: `docs/planet-layer/STATE.md`, section 3. Since 29 Oct `PARAMS` hold the whole working baseline,
so a bare `simulate_plates` run is the current model (older `.cmd` files still pass the same values explicitly).
Every value's source: `docs/planet-parameter-audit.md`.

## Working on the machine

Since 26 Nov (journal 149) Claude works as Claude Code on the user's Windows machine, in this repo: it runs tests,
sweeps and probes itself (commands in `CLAUDE.md`). The cloud-session and device-shell workflow of passes 1–110 (staging,
md5-checked copies, the Project mirror) is retired; its tools stay in `tools/device_runs/` and `tools/device_stubs/`
(untracked), and its leftover copy folders (`outputs/xfer-p*`, `outputs/p*sync`, `outputs/claude-sync`,
`outputs/_sync`, `outputs/mirror`) can be deleted.

Old sweep folders were renamed to the short naming on 24 Oct; `outputs/planet-calibration/renamed-2026-10-24.json` and each sweep's `sweep.json` (`renamed_from`) list the old names; stored paths in planet-landscape runs were rewritten.

Data added 8 Nov (pass 77): `data/Lamb2020/` (Lamb et al. 2020, G-cubed, Zenodo 4031646; ds02.xyz continental means of elevation, Priestley & McKenzie lithosphere and crust; ds03-ds07 1-degree GMT grids of the whole-lithosphere-isostasy anomaly and its density / thickness perturbations). Probe: `outputs/planet-calibration/precheck-p77-lithosphere/lith_crust.py <arm folders>` (the planet's lithosphere against its crust beside ds02).

Data added 9 Nov (after pass 79): `data/Hoggard2020/twksd-osfstorage-archive/supplementary_datasets/lithospheric_thickness_maps/` (Hoggard et al. 2020, Nature Geoscience 13, 504; OSF https://osf.io/twksd): `global/SL2013sv|CAM2016|3D2015-07Sv|SLNAAFSA/<name>.csv|.nc|.tif` (0.5 deg LAB depth, km; CSV columns lon 0-360, lat, LAB), `australia/AuSREM|FR12|Y14/`. The `.htm` page save beside it is not data. Probe: `outputs/planet-calibration/precheck-p80-hoggard/hoggard_first_read.py` (SL2013sv on CRUST1.0 continental cells by age class and crust thickness; run from the repo root). Pass 80, same folder: `hoggard_law.py` (the cooling-form fit and class means on the n = 217 continent nodes, all four maps), `hoggard_table.py` (the monotone class tables, `lith_frame` 'lamb'), `static_frame.py <arm>` (the frame's term change on an arm's 0 Myr states), `lith_crust2.py <arms>` (lith_crust in each run's own frame + Hoggard's node reference), `precheck_read.py <runs>`; `lithosphere.earth_lamb_table()` recomputes the law.

Pass 81 (11 Nov), `outputs/planet-calibration/precheck-p81-ltlink/` (run from the repo root): `earth_join.py` (Earth's seismic L against crust by distance from the edge: per-bin rho and L quantiles, the copula self-check), `by_distance.py <snapshot> <arm>` (crust and L by distance, planet beside Earth), `where_misfit.py <arm> [snapshot]` (L by crust bin split into old / young lithosphere), `young_thick_earth.py` (SL2013sv under Cenozoic CRUST1.0 classes by region), `young_thick_planet.py <arm>` (the planet's young lithosphere under crust > 45 km), `start_static.py <seeds>` (the start's L by crust under each start_lithosphere), `identity.py <repo> <out> [params]` (step hashes, n = 48), `belt_diag.py` (n = 96: how often margin shortening thickens belt nodes, what resets young thick lithosphere), `precheck_read.py <runs>`; the cloud pre-check (seed 1012) read in `precheck_read_1012.txt`. `lithosphere.earth_start_rho()` recomputes EARTH_START_RHO.

Step-back of 11 Nov (journal 106), `outputs/planet-calibration/precheck-p82-stepback/` (run from the repo root with the folder on PYTHONPATH; numpy only, h5py for `earth_dyn.py`; default arm `lith_frame-lamb` of `sweep-20261109-222925`, another arm as the first argument): `common.py` (a snapshot split into the elevation law's terms; Earth on the nodes), `three_factor.py` / `two_factor.py` (land p50 with the sea at the datum, the continents' level and spread mapped onto Earth's: the split), `slices.py [arm [F]]` (every term in quantile slices of land elevation; F 0 = land above the datum), `continent.py` (the same for crust >= 30 km on the datum), `hyps.py` (the hypsometric curves on one datum), `basin.py` (the room below the datum by class: why the sea is low), `floor_law.py` (Earth's floor against GDH1 + sediment + crust; area, age mix, depth by term), `crust_classes.py`, `counter.py [arm [tag]]` (static what-ifs with the sea re-solved), `spread.py` (what holds the continents' spread), `split_check.py` (journal 98's column_split in both orders and bin widths), `seeds.py`, `series.py`, `earth_dyn.py` (Holdt 2022's residual topography on Earth's land); each prints to its `.txt`.

Pass 82 (13 Nov, journal 107): `planet_tectonics.isostasy` gains `ocean_depth(age, p)` (`ocean_depth_rule`: 'gdh1', 'earth', 'earth_all'), the tables `EARTH_FLOOR_AGE_MYR` / `EARTH_FLOOR_DEPTH_M` and `earth_floor_table()` (recomputes them from `outputs/planet-reference/earth-n217.npz`, `earth-seafloor-age-n217.npz`, `globsed-n217.npz` and CRUST1.0); `tests/test_ocean_depth.py`. `outputs/planet-calibration/precheck-p82-floor/` (run from the repo root): `static_floor.py [arm]` (the static size of the floor laws on an arm's 0 Myr states), `precheck_read.py <runs>` and `run_pair.sh` (the cloud pre-check, seed 1013), `precheck_read_1013.txt`. The step-back's probes take an arm as their first argument (`three_factor.py`, `basin.py`, `continent.py`, `hyps.py`, `slices.py`, `counter.py`); `common.py` reads the floor's term in the run's own law. The L–T Link Sweep's `reviews/` hold `three_factor_…`, `basin_…` and `continent_…` for the adopted arm.

Pass 83 (13 Nov, journal 108): PARAMS `ocean_depth_rule` 'earth' (adopted). `outputs/planet-calibration/precheck-p83-sediment/` (run from the repo root; arms as arguments): `sediment_where.py` (bulk sediment by domain: continent above / under the sea, floor by distance from the label-free continent and by age, Earth against the arms), `sediment_by_height.py` (the continents' sediment by elevation band), `wedge_room.py` (S's room on 0 Myr states, the floor against Earth's rise profile), `precheck_read.py <runs>` and `precheck_read_1014.txt` (S's full-length cloud pre-check, seed 1014; the runs stayed in the cloud).

Pass 84 (14 Nov, journal 109): PARAMS `margin_wedge` True (adopted); `crust_flow_rule` built (off). `outputs/planet-calibration/precheck-p84-thicktail/` (run from the repo root): `thick_tail.py <arms> [--seeds]` (label-free continent by crust band at 0 Myr and over the window, Earth on CRUST1.0; the steady Moho temperature, the elevation of crust > 45 km, the flow's substeps and ceiling share), `precheck_read.py <runs> [seed]` and `precheck_read_1015.txt` (the full-length cloud pre-check of the four flow rules, seed 1015; the runs stayed in the cloud).

Pass 85 (15 Nov, journal 110): PARAMS `crust_flow_rule` 'rey' (adopted); `sediment_entrainment` built (off; `planet_landscape.graph_landscape.erode_and_deposit_cover`, `surface_step(cover=...)`); `tests/test_sediment_cover.py`. `outputs/planet-calibration/precheck-p85-cover/` (run from the repo root): `precheck_read.py <runs> [seed]` and `precheck_read_1016.txt` (the full-length cloud pre-check, bedrock / cover, seed 1016; the runs stayed in the cloud), `gate.py <seed folders>` (the elevation gates pooled as elevation_check reads them, and by snapshot), `gate_cause.py <seed folders>` (the 0 Myr young-ocean offset by quartile of nearby sediment), `gate_1016.txt`.
Pass 86 (15 Nov, journal 111): the Sediment Cover Sweep read (`outputs/planet-calibration/sweep-20261115-141434`); PARAMS `sediment_entrainment` 'cover' (adopted); `tests/test_plates.py`'s three ledger tests run under both rules, each patching its own kernel. Step-back after it: journal 112.
Pass 87 (15 Nov, journal 113): no code change. `Arc Accretion Sweep.cmd` (root). `outputs/planet-calibration/precheck-p87-arcs/` (run from the repo root): `precheck_read.py <runs> [seed] [arms]` (a cloud pre-check's runaway, arcs, land, sea, crust, gates; arms default control / bd300 / bd1000), `gate.py <seed folders>` (pass 85's), `gate_cause.py <seed folder> <snapshot stems>` (the young-ocean offset by quartile of nearby sediment and of nearby column), and the seed-1017 reads `precheck_read_1017.txt`, `crust_budget_1017.txt`, `gate_1017.txt`, `gate_cause_1017.txt`, `arc_dock_probe_1017.txt` (the runs stayed in the cloud).
Pass 89 (16 Nov, journal 115): PARAMS `start_sediment` built (off; `planet_tectonics.start.start_sediment`, constants `EARTH_STABLE_SED_BULK_M` / `_RHO` / `_FIELD` in `params`, `PlateSim.seed`); `tests/test_start_sediment.py`. `Start Sediment Sweep.cmd` (root). `outputs/planet-calibration/precheck-p89-startsed/` (run from the repo root): `earth_start_sed.py` (Earth's cover on the stable domain: quantiles, correlation with the crust, by distance), `sed_vario.py` (its correlation with distance against random fields), `precheck_read.py <runs> [seed] [arms]` (where a start's cover goes: land, sea, continents on the datum, sediment by place, against time; arms default control / all), `t3_origin.py <arms>` (T3 by its continental side's origin and piece size, window −100 … 0), and the seed-1018 reads `precheck_read_1018.txt`, `gate_1018.txt` (pass 87's `gate.py`), `t3_origin_1018.txt` (the runs stayed in the cloud).
Pass 90 (17 Nov, journal 116): the Start Sediment Sweep read (`outputs/planet-calibration/sweep-20261117-195758`); PARAMS `start_sediment` 'all' (adopted); `planet_reviews.passive_survival` books the stock and ends by birth type (start / rifted / converted; `pool(...)['by_birth']`, output only); tests that read a mechanism on a bare start pin `start_sediment` 'none' (`test_plates`, `test_lithosphere`, `test_pelagic`, `test_ocean_depth`). No new `.cmd`.
Pass 91 (18 Nov, journal 118): `outputs/planet-calibration/precheck-p91-thin/` (`thin_where.py <tag> <arms[@tag]>`, `thin_setting.py`). No code change.
Pass 92 (18 Nov, journal 119): PARAMS `backarc_extension` (off; `CrustMixin._backarc_extension` / `_backarc_strips`, ledger `backarc`, constants `BACKARC_PROFILE_KM` / `_W` in `params`), `rollback_rule` 'fixed' / 'lallemand' (`_rollback`, `rollback_sb04_mm_yr`, `rollback_sb04_slope`); every run books its overriding trench by regime (`overriding_*` in the erosion totals, output only); `tests/test_backarc.py` (in `run_sweep.PLANET_TESTS`). `Back Arc Sweep.cmd` (root). `outputs/planet-calibration/precheck-p92-backarc/` (run from the repo root): `thin_by_trench.py` (Earth's thin crust by distance to subduction: the band), `trench_kinematics.py <arms>` (the upper plate's regime from snapshots under three trench laws), `regime_split.py <arms>` (the runs' own regime record and back-arc steps, against Earth's transects), `thin_setting_planet.py <arms>` (inland thin crust beside subduction), `thin_bands.py <tag> <seed folders>` (thin share by distance from the edge without ETOPO), and the seed-1019 reads `precheck_read_1019.txt` (pass 89's reader), `gate_1019.txt` (pass 87's `gate.py`), `regime_split_1019.txt`, `thin_1019.txt` (the runs stayed in the cloud).

Pass 93 (19 Nov, journal 122): the Back Arc Sweep read (`outputs/planet-calibration/sweep-20261119-182758`); PARAMS `backarc_extension` True and `rollback_mm_yr` 9 (default; arm C is today's control and the next sweep's identity reference). No new scripts or `.cmd`.

Pass 94 (19 Nov, journal 124): PARAMS `water_load_rule` 'parts' (default) / 'column' (`SurfaceMixin.elevation`); `tests/test_water_load.py` (in `run_sweep.PLANET_TESTS`). `Water Load Sweep.cmd` (root). `outputs/planet-calibration/precheck-p94-level/`: `level_split.py [arm]` (the level by crust bin and term, planet against Earth, the ranking rule), `rest_split.py [arm]` (the column's remainder: water terms and flexure; the local column with one water decision, planet and Earth), `precheck_read.py` / `precheck_gate.py` / `precheck_detach.py` (cloud pre-check readers; `precheck_1007.txt`). Both probes read Earth through `precheck-p82-stepback/common.py` (`P82_CACHE` optional) and Holdt's field with h5py. `tools/device_runs/mirror_split.py`.

Pass 95 (20 Nov, journal 126): the Water Load Sweep read (`outputs/planet-calibration/sweep-20261119-215825`); PARAMS `water_load_rule` 'column' (default; its arm is the next sweep's identity reference). PARAMS `sediment_rock` 'none' (default) / 'burial' and `rock_depth_m` (a `rock` field on every plate and in the world, carried with the sediment; `SurfaceMixin._erode` passes the loose part as cover and books cuts into rock; `PlateSim.step` lithifies below `isostasy.loose_cap`; `isostasy.solid_above`; snapshot `sediment_rock_m` when on); `tests/test_sediment_rock.py` (in `run_sweep.PLANET_TESTS`). `scripts/simulate_plates.summary` writes the plate layer's crust ledger to every series entry (`crust_ledger_km3`, `sim.ledger`, output only; `tests/test_crust_ledger_series.py`, in `PLANET_TESTS`). `Rock Cover Sweep.cmd` (root). `outputs/planet-calibration/precheck-p95-v3/` (run from the repo root): `v3_per_seed.py <arms>` (crust_budget's closure residuals per seed), `v3_steps.py <seed folders>` (the per-step crust residual and its largest steps), `v3_events.py <arms>` (the per-step residual split by the step's events: the large ones are merges), `v3_split.py <arms>` (runs since pass 95: the residual split by the series' crust ledger into merge, pieces, holes, update and closure; the update as a share of crystalline erosion). `outputs/planet-calibration/precheck-p95-rock/`: `precheck_read.py` / `precheck_gate.py` / `precheck_detach.py` (pass 94's readers on seed 1020), `precheck_bins.py <arms>` (sediment, elevation on the datum, share under it and the rock share by total-thickness bin), `precheck_1020.txt`.

Pass 96 (20 Nov, journal 129): the Rock Cover Sweep read (`outputs/planet-calibration/sweep-20261120-190819`); PARAMS `sediment_rock` 'burial' (default; its arm is the next sweep's identity reference). PARAMS `start_cover` 'copula' (default) / 'accommodation' (`start.start_sediment(..., bare=)`, `StartMixin._init_supercontinent` after the lithosphere ages) and `EARTH_STABLE_SED_BARE` (exported by `plates`); `tests/test_start_cover.py` (in `run_sweep.PLANET_TESTS`); the tests pinning `sediment_entrainment` 'bedrock' pin `sediment_rock` 'none' beside it. `Start Cover Sweep.cmd` (root). `outputs/planet-calibration/precheck-p96-spread/` (run from the repo root): `dyn_inland.py <arms>` (the dynamic topography on land by distance inland and by elevation, Earth's Holdt 1-30 against the planet's; needs h5py), `dyn_crust.py <arms>` (on the continent, land and drowned crust, by total-crust bin), `dyn_tail.py <arms>` (the continents' quantiles and share under the datum of z and z - dyn), `drowned_band.py [--t=<snapshot>] <arms>` (the label-free continent by elevation about its sea: crust, sediment, distance from the edge, the field, ages), `cover_accommodation.py <arms>` (the cover's correlations with the crust and the bare level, Earth's stable domain against the planet at -250 and 0 Myr), `precheck_cover.py` (the cloud pre-check's planet-only reader), `precheck_1022.txt`.

Pass 97 (20 Nov, journal 130): the Start Cover Sweep read (`outputs/planet-calibration/sweep-20261120-212152`); PARAMS `start_cover` 'accommodation' (default; its arm is the next sweep's identity reference); with `start_sediment` 'none' the rule is moot (no error). PARAMS `marine_diffusion` 'uniform' (default) / 'none' (`surface._erode` sets the kernel's `Kd_marine` to 0 on the plate grid); `tests/test_marine_diffusion.py` (in `run_sweep.PLANET_TESTS`); `crust_review.PREDATING` gains `marine_diffusion` 'uniform'. `Marine Diffusion Sweep.cmd` (root). `outputs/planet-calibration/precheck-p97-tail/` (run from the repo root): `drowned_setting.py <arms>` (the drowned continent at -1,000 ... -200 m against land: near subduction, lithosphere age, crust), `shelf_profile.py <arms>` (the submerged continent's depth p25 / p50 / p75 by distance from land, Earth (ETOPO, CRUST1.0, ice out) against the planet at 0 Myr), `precheck_read.py` (the cloud pre-check's reader: gates, highest node, land, the continents on the datum, the drowned band, the shelf profile), `drowned_band.py` (a copy of pass 96's, imported by the reader), `precheck_1023.txt`.

Pass 99 (21 Nov, journal 132): PARAMS `flow_power` 'flow' (default) / 'measured' (with `dyn_rule` 'slabs': `mantle_flow.MantleFlow.update` rescales each degree of the flow to `mantle.measured_power_air_m2`, keeps `raw_power`; `Mantle.air` hands the start's measured field over to it in one `dt_knot_myr`; `sim` draws the measured field's stream for it); snapshot field `flow_power_raw_m2` (contract); `tests/test_flow_power.py` (in `run_sweep.PLANET_TESTS`); `crust_review.PREDATING` gains `flow_power` 'flow'. `Placed Field Sweep.cmd` (root; calls `planet_reviews.dynamic_topography` on the two arms and pass 96's `dyn_tail` / `dyn_inland`, pass 98's `drowned_split` / `drowned_land` beside the usual probes). `outputs/planet-calibration/precheck-p99-field/` (run from the repo root): `precheck_read.py <arms>` (the cloud pre-check's reader: pass 97's plus the field on the continents, z − dyn quantiles, corr(field, distance to young slabs), the young floor), `precheck_detach.py <arms>` (V4 on seed 1024), `precheck_1024.txt`, `crust_budget_{control,placed}.txt`.

Pass 100 (21 Nov, journal 134): the Placed Field Sweep read (`outputs/planet-calibration/sweep-20261121-133838`); PARAMS `dyn_rule` 'slabs' and `flow_power` 'measured' (default; arm `dyn_rule-slabs_flow_power-measured` is the next sweep's identity reference). Tests updated to the new default (`test_dyn_measured`, `test_flow_power`, `test_mantle_flow`: their D-as-built runs name `flow_power` 'flow'). No new `.cmd`.

Borrowed control (21 Nov, journal 135): `scripts.sweep_plates` `--borrow` / `--check-seeds` (`plan_jobs`, `borrow_seed`, `same_run`, `check_borrow_source`), `scripts.run_sweep --borrow-control`; `tests/test_borrow_control.py` (in `run_sweep.PLANET_TESTS`). Use it when the [reference matches the requested seed set and cadence](../CLAUDE.md#plate-sweep-workflow).

Pass 101 (21 Nov, journal 136): PARAMS `flow_placed` 'all' (default) / 'earth_corr' (`mantle.EARTH_SLAB_CORR`, `mantle.placed_share`; `MantleFlow` scales its target power by the share; `Mantle.unplaced` the plate-blind rest's knots, `Mantle._knots_at`); `planet_reviews.dynamic_topography` reads the whole air field when `flow_placed` is not 'all'; `crust_review.PREDATING` gains `flow_placed` 'all'; contract `plate-snapshots.md`; `tests/test_flow_placed.py` (in `run_sweep.PLANET_TESTS`). `Placed Share Sweep.cmd` (root; borrowed control). `outputs/planet-calibration/precheck-p101-degree/` (run from the repo root): `degree_split.py <arms> [--tags ...]` (the field by degree band on the drowned crust and land by distance inland, Earth's Holdt 1–10 / 11–30 beside), `trench_field.py <arms>` (continent by distance from subduction: field l ≤ 10 / > 10, drowned share; Earth from Bird's SUB steps), `planet_pb.py <arms>` (corr(field band, distance to subduction)), `earth_pb.py` (Earth's counterpart), `earth_degree_corr.py` (r_l of VD2020 with E3 and E1; writes `earth_degree_corr.npz`), `reader_check.py` (VD2020's harmonic convention against Holdt), `e3_thermo.py` (E3's present-day field with 'thermo' from pass 50's loads; `e3_thermo_H.npz`), `precheck_read.py` / `precheck_detach.py` (pass 99's, for the seed-1026 pre-check), printouts `*.txt`.

Run speed (21 Nov, journal 133): `planet_tectonics.graphops.two_big_pieces` (the split candidates' exact screen, used by `EventsMixin._chord_line`); `tests/test_split_screen.py` (in `run_sweep.PLANET_TESTS`). No new `.cmd`.

Pass 103 (21 Nov, journal 139): PARAMS `rift_traction` False (default) / True (`EventsMixin._cut_forces` adds the flow's basal traction; `MantleFlow.placed_velocity`, `MantleFlow.scale`); `tests/test_rift_traction.py` (in `run_sweep.PLANET_TESTS`). `Rift Traction Sweep.cmd` (root; borrowed control). `outputs/planet-calibration/precheck-p103-meet/` (run from the repo root): `earth_cont_corr.py` (Earth's residual topography against its continents by degree, oceans only beside), `planet_cont_corr.py <arms> [--tags ...]` (the same on the planet: whole field, placed part, rest), `cont_spectrum.py <arms>` (the continent function's degree-1 share and resultant), `traction_read.py <arm>` (the placed flow under the biggest continental plate), `split_log_run.py <out> <seed> [k=v ...]` (cloud: a full run with every split draw logged) and `read_splitlog.py <log>`; printouts beside them (`precheck_1027*.txt`, `splitlog_*.txt`).

Pass 104 (22 Nov, journal 140): PARAMS `rift_traction` True; `mantle_flow.point_alm` and `SphereFlexure.deflection` run ducc0's adjoint on one thread (repeatability at `threads` 2); `crust_review.PREDATING` `rift_traction` False. `Repeatable Control.cmd`, `Long Diagnostic Run.cmd` (root). `outputs/planet-calibration/precheck-p104-repeat/` (run from the repo root with the device shell's PYTHONPATH): `rep.py <n> <seed> <threads> <steps> <out.json>` (md5 of every `state()` array per step: run it twice side by side and compare, or against another code tree's PYTHONPATH), `which.py <threads>` (which flow transform fails to repeat), `which2.py <threads>` (every ducc0 general transform, repeated), `det2.py` (synthetic points); `results.txt`.

Pass 105 (23 Nov, journal 142): the orogeny-age hand-off: `planet_landscape.coupling.erodibility_map` (rule 'plate': the plate layer's law on its nodes, NaN old, then the erodibility sampled; 'legacy' replays only), `coupling.erodibility` maps NaN to stable, `PlateHistory.sample(..., fill=0.)`; `build_forcing` no longer writes `orogeny_age_myr.npy`; `run_planet_landscape` `--forcing`, `--age-rule`, `stats.json` keys `age_rule`, `forcing`, `erodibility`; contract `plate-snapshots.md` (NaN is the age's validity mask); `tests/test_coupling.py` two tests. `Age Handoff Replay.cmd` (root). Probes: `outputs/planet-calibration/precheck-p105-age/` (`support_omission.py <plate seed folder> [window]`: the lithospheric-support change the landscape forcing omits, `support_omission.txt`; `replay_compare.py <chain run> <replay folder>`), `outputs/planet-calibration/precheck-p105-trace/` (`trace_shore.py warm | trace --mode default/smoothed/null/null_raw | summary | check-identity`: the shoreline and lowland trace through one step's operations; cloud results copied into `cloud-1028/`).

Pass 107 (26 Nov, journal 144): PARAMS `return_transfer` 'read' (default) / 'conservative' / 'matched' / 'state' (`CompositionMixin._update_rasters`, `_return_pairs`, `_conserved`; 'state' books ledger `return_state`; the rescaling's volume in `erosion_totals['return_rescaled_<thick|sed|rock>_m3']`, the clamp's in `return_sed_clamped_m3`) and `compose_map` 'nearest' (default) / 'matched' (`_world_from`, `_match_reads`); `tests/test_return_transfer.py` (in `run_sweep.PLANET_TESTS`). Probes `outputs/planet-calibration/precheck-p107-transfer/`: `trace_shore.py` (pass 105's trace; `trace` takes `--param k=json`, `--tag`, `--no-rescale`, and fills PARAMS keys a pickle predates), `geography.py <arm> [<arm> ...] [--window 40] [--json f]` (STATE 4a with the trace's definitions per arm and seed, endpoint and window, paired differences, Earth on ETOPO n = 217 without ice; runs in the device shell without numba in ~6 s per arm), `rule-compose.md`, `cloud-1028/` (the paired traces, `compare.txt`), `precheck_gate.py <seed> <arm> ...` (pass 94's gate check with the seed as an argument), `precheck_1029/` (the full-length pre-check's readings: gates, max elevation, crust budget, plate pieces, geography). No sweep `.cmd` (the arm was rejected on its pre-check).

Pass 108 (26 Nov, journal 145): PARAMS `remap_rule` 'nearest' (default) / 'tent' / 'overlap' (`CompositionMixin._world_from` → `_tent_gather` with `_tent_weights` or `_overlap_weights`, weights kept in `self._tent`; `_update_rasters` → `_tent_return`, per crust type through `_conserved`); `tests/test_remap_tent.py` (in `run_sweep.PLANET_TESTS`). `Remap Sweep.cmd` (root). Probes `outputs/planet-calibration/precheck-p108-floor/`: `trace_shore.py` (pass 107's trace; `trace --floor` adds the floor readings on each step's `end`: `F_*` / `A_*` = flexure / local Airy with the world's continental crust (T), sediment (S), thermal age (A) smoothed 100 km alone and together; `ret_same`, `ret_next` = the plate rasters read at this and the next rotation; `world_next`, `world_next_local` = the world's own end state carried to the next rotation; `check-identity --floor`), `read_floor.py <trace.jsonl>` (applies `rule-floor.md`), `v3_probe.py <warm dir> <rule> [K]` and `v3_stage.py <warm dir> <rule> [K]` (a few steps from the warm state: the crust ledger by key against crust_budget's booked terms; the world's continental volume by stage against the plates' increments), `rule-floor.md`, `expect-tent.md`, `cloud-1028/` (the traces and readings), `precheck_1030/` (the full-length pre-check's readings).

Pass 109 (26 Nov, journal 147): `_tent_return` conserves net volume per plate and crust type (additive; world nodes typed by `self._tent_type`, set in `_tent_gather`); `_update_rasters` clamps plate crust at zero under 'tent' / 'overlap' (`erosion_totals['return_thick_clamped_m3']`); `tests/test_remap_tent.py` (15 tests). `Remap Sweep.cmd` header updated (re-run). Probes in `outputs/planet-calibration/precheck-p108-floor/`: `factor_probe.py <warm dir> <rule> [K]` (every return rescaling's gain and loss factors; written for the old rescaling), `fix_probe.py <rule>` and `neg_probe.py` (the warm state's plate crust range, the correction and clamp volumes, the negative nodes; paths to the cloud's warm pickle inside), `cloud-1028/trace-default-overlap3-floor.jsonl` (the fixed arm's trace), `precheck_1031/` (the fix's full-length pre-check).

Pass 110 (26 Nov, journal 148): PARAMS `rift_area` 'world' (default) / 'plates' (`CrustMixin._rift_pure_shear` → `_opened_area`; `crust_kernels.rift_pure_shear(..., opened=None)` is a Python wrapper of the numba `_rift_pure_shear_kernel`, `_pure_shear_apply` takes `opened`; `erosion_totals['rift_unopened_nodes']`); `tests/test_rift_area.py` (in `run_sweep.PLANET_TESTS`). `Rift Area Sweep.cmd` (root). Probes `outputs/planet-calibration/precheck-p110-rift/`: `rule-rift.md` (the probe's question and reading rule, written first), `rift_probe.py <warm dir> <remap_rule> [K] [--param k=v]` (per step from a warm state: the zone's thinning, the gaps' world crust, the area the plates open over each gap, what the new plate nodes take; hooks only), `probe-nearest.log`, `probe-overlap.log`, `probe-overlap-plates.log`, `precheck_1032/` (the full-length pre-check's readings: gates, max elevation, crust budget, v3_split, plate pieces, geography, `continent_datum.txt`). The warm state (cloud seed 1028 at −20 Myr) is rebuilt with `precheck-p108-floor/trace_shore.py warm <out> --n 217 --years 250 --stop -20 --seed 1028` (~20 min in the cloud).

Pass 111 (26 Nov, journal 150): no default changed. Probes `outputs/planet-calibration/precheck-p111-confirm/`: `prediction.md` (a terrain prediction for C on 2001–2006, frozen before runs that were then not made: C was not adopted), `rule-lith.md` (the lithosphere-age probe's question and rule, written first), `lith_age.py <arm A> <arm C> [seeds]` (area-weighted mean continental lithosphere age and the share younger than 200 Myr, every snapshot, paired by seed), `lith_age.txt`.

Pass 112 (27 Nov, journal 153): `_tent_return` is material-aware (gains and losses split before mixing; losses debited by each contributor's material above `_return_floor`; gains and losses closed per plate and crust type by rescaling only the nodes that took them; `erosion_totals['return_shortfall_<field>_m3']`, `['return_unplaced_<field>_m3']`); `tests/test_return_material.py` (in `run_sweep.PLANET_TESTS`). `Transfer Sweep.cmd` (root). Probes `outputs/planet-calibration/precheck-p112-transfer/`: `rule.md` (written first), `trace.py --seed S --steps K` (per step: oceanic crossings below 6,999 m in the return, thinnest oceanic node, deficit, requested loss, booked shortfall / unplaced / clamped), `ocean_thin.py <arm> ...` (every snapshot, seeds from the folder), `prediction.md` (C on 2001–2006, frozen before the sweep), `nan_probe.py --seed S --steps K` (replays a sweep seed as the sweep runs it, checks every return call for non-finite values and the state against the sweep's snapshots), `short_split.py --seed S --steps K` (splits the booked shortfall by cause; its split columns use version 2's owned-only contributors). PARAMS `remap_rule` 'overlap' and `rift_area` 'plates' are the default since this pass. `precheck-p82-stepback/common.py` reads the seeds from the environment variable `PLANET_SEEDS` when set (default 1001–1006), and `precheck-p94-level/level_split.py` takes its parameters from the first of them.

Independent review (22 Nov, journal 141): `docs/review/2026-11-review.md` (published; the user committed it), its working files in `outputs/review-astra/` (probes run from the project root with `.venv\Scripts\python.exe`; the device shell needs the usual PYTHONPATH), and `outputs/review-astra/long-checks.ps1` (`-Check Repeat | Chain | LongSeed2`, each into a fresh `runs/<Check>-<id>/`). No code changed.

Second independent review (27 Nov, journal 151): `docs/review/2026-11-27-review.md`, its probes in `outputs/review-astra/2026-11-27/` (above; their `.csv` tables and `high-country.png` are untracked). `planet_reviews.geography` gains `far300_sea`, `low_far300_sea`, `shelf200`, `coast_step` (`tests/test_geography.py`); its re-read of the Rift Area Sweep is `sweep-20261126-161947/reviews/geography-151.txt` / `.json`. No model code changed.

Review harness (3 Dec, journal 191): `reviews/` at the repo root. `README.md` is the independent review procedure; `TEMPLATE.md` is the report's shape. Each new review goes in `reviews/YYYY-MM-DD-reviewer/` (report, first read, probes); since `0269145` these folders stay local (`.gitignore`), so the journal entry that records a review carries its numbers. Third review (Codex, 3 Dec, journal 192): `reviews/2026-12-03-codex/` (`tectonics.py`, `mechanisms.py`, `probe.py`, run from the repo root with `-B`).

Speed work (27 Nov, journal 154; no model change): `planet_grid.jit.prange` / `set_threads`; `parallel=True` on `fields.nearest_entries` and `crust_flow.edge_kappa` / `diffuse_edges` / `_flux_table`; `CompositionMixin._forward_nodes` (the forward map per rotation, kept for the step) and `Mantle._disc` (kept per live hotspot); `tests/test_parallel_kernels.py` (in `run_sweep.PLANET_TESTS`). `scripts.run_sweep` runs the tests on pytest-xdist (`pytest_cmd`, `TEST_WORKERS`, `TEST_THREADS`; `requirements-dev.txt`). `outputs/planet-calibration/precheck-speed/` (run from the repo root): `ident.py n seed threads steps out.json` (an md5 per step of every state array, plate raster, the flow's coefficients and the ledgers), `compare.py a.json b.json` (IDENTICAL or the first differing step), `timing.py n seed threads steps` (seconds per step as the driver steps; threads 0 = all cores; run from the checkout being timed with `PLANET_DATA` set).

Pass 113 (28 Nov, journal 158): no default changed. Probes `outputs/planet-calibration/precheck-p113-lith/`: `rule.md` (written first), `column_split.py` (C − A's continental datum level split by column term on the development seeds' window −40 … 0 Myr, with the land counterfactual), `lith_budget.py --seed S --arm A|C [--years K]` (replays a sweep trajectory as the sweep runs it, books the plates' continental mean L by process per step on parcels and checks the end state against the sweep's snapshot), `run_all.py` (the twelve replays, eight at a time, into `runs/`), `read_budget.py` (reads them against the rule).

Pass 114 (28 Nov, journal 159): PARAMS `therm_read` 'remap' (default, as built) / 'nearest' (`CompositionMixin._tent_gather` skips the thermal age's weighted mean); `tests/test_therm_read.py` (in `run_sweep.PLANET_TESTS`). `Thermal Read Sweep.cmd` (root). Probes `outputs/planet-calibration/precheck-p114-therm/`: `geo_counterfactual.py` / `.txt` (pass 113's land counterfactual extended to every geography measure: the prior for the prediction), `prediction.md` (frozen before the sweep), `column_pair.py <control arm> <arm>` (pass 113's Stage 1, the continents' datum level by column term, for any two arms; seeds from `PLANET_SEEDS`), `def-*.json` (the default path's fingerprints against `precheck-speed/new-*.json`), `pytest_all.txt`.

Pass 115 (28 Nov, journals 160–161): probes `outputs/planet-calibration/precheck-p115-basement/`: `rule.md` (written first), `replay.py [--stop T]` (replays confirmation seed 2001 under `therm_read` 'nearest' as the sweep ran it, checks against every saved snapshot, and names the sub-step that makes oceanic crust below 6,999 m; integrity only, with the user's leave), `replay.txt`, `replay_split.txt`, `ocean_thin_net.py <arm> ...` (the basement veto: the deficit below 7 km net of the booked subaerial erosion of normal oceanic crust, and the return's clamp; replaces `precheck-p112-transfer/ocean_thin.py` as a veto), `pytest_all_new_default.txt`. PARAMS `therm_read` 'nearest' is the default since this pass.

Pass 116 (28 Nov, journal 162): probes `outputs/planet-calibration/precheck-p116-long/`: `rule.md` (written first), `book_long.py <seed folder> ... [--step N]` (a run's crystalline continent change by booked term per interval, from its stats series: the plate ledger's parts and the erosion totals), `read_long.py <seed folder> [--maps 250,500 --png out.png]` (per 100 Myr: plates, continental area and volume, land, sea, mean L, area formed in the run, self-made lithosphere and its L; equirectangular maps with `elevation_shading.CMAP`). `Billion Year Run.cmd` (root).

Pass 117 (28 Nov, journal 163): no default changed. Probes `outputs/planet-calibration/precheck-p117-spread/`: `rule.md` (written first), `spread_terms.py` (the land's low / middle / high elevation slices split by column term on the development window, today's default and C against Earth on the same law; all land and far land), `low_crust.py` (the low and middle slices by crystalline crust bin, and their share within 150 km of water).

Pass 118 (28 Nov, journal 164): no default changed. Probes `outputs/planet-calibration/precheck-p118-crust/`: `rule.md` (written first), `crust_budget.py --seed S [--years K]` (replays a trajectory of today's default as the sweep runs it, checks it against the sweep's snapshots, and books the continental crust thickness on persistent plate parcels by origin kind and process; each world increment component passed through the return on its own), `run_all.py` (the six replays at once into `runs/`), `read_budget.py` (the land slices' contrasts by term).

Pass 119 (28 Nov, journal 165): no default changed. Probes `outputs/planet-calibration/precheck-p119-normal/`: `rule.md` (written first), `normal_tail.py` (land on 35–45 km and 33–47 km crystalline crust: its low tail and median split by column term on the development window against Earth, with Earth's alternative readings).

Pass 120 (28 Nov, journal 166): no default changed. Probes `outputs/planet-calibration/precheck-p120-subduction/`: `rule.md` (written first), `crust_budget_sub.py` (pass 118's observer with `_subduction_thickening` split into arc addition, forearc erosion, the floor clamp, docked arcs, margin shortening and back-arc extension, plus each rule's volume rate on continental crust), `run_all.py`, `read_budget.py`. `outputs/planet-calibration/precheck-earth-map/earth_map.py [out.png]`: Earth (ETOPO on n = 217) drawn as the planet maps are (equirectangular, `elevation_shading.CMAP`).

Pass 121 (28 Nov, journal 167): no default changed. Probes `outputs/planet-calibration/precheck-p121-margins/`: `rule.md` (written first), `margins.py` (forearc erosion, arc addition and back-arc thinning per km of continental overriding trench from pass 120's rates and the stats series; ocean consumed per km of overriding trench against Earth's production over PB2002's SUB length; the regime share; the thin-crust excess by distance to subduction against CRUST1.0 and Bird 2003).

Independent Moho data (28 Nov, journal 171): `data/moho/` (the user's downloads, in `planet_earth.manifest`: `moho_usgs`, `moho_grad2009`, `moho_ausmoho_points`, `moho_alps_rf`, `moho_szwillus2019`, `moho_sam2019`, `moho_china_he2014`); `outputs/planet-calibration/precheck-p122-moho/moho_on_grid.py` puts them on the n = 217 grid as `outputs/planet-reference/moho-independent-n217.npz` (node means and counts per source; since journal 173 also South America and China, and inverse-variance weighted point means; run with `-I`). `test1_ordinary.py` there is pass 122's Astra test 1 (independent Moho against CRUST1.0 on ordinary crust, 1° cells; journal 174).

Pass 123 (29 Nov, journal 175): no default changed. `outputs/planet-calibration/precheck-p123-terms/test2_terms.py` is Astra's test 2: the column law on Earth's columns under 32 laws (the model's Te 30 km flexure or p5c's local Airy × 'pressure' / 'uniform' × L capped / uncapped × SL2013sv, CAM2016, 3D2015-07Sv, SLNAAFSA); instrumented residual slopes on ordinary crust with block-bootstrap intervals, the spread, the thick-root shortfall, and the spread on continuous independent maps.

Pass 124 (29 Nov, journal 177): PARAMS `thickening_local_isostasy` (False; `surface._elevation_with_sediment`), test `test_thickened_belt_stands_at_its_own_airy_level`; `outputs/planet-calibration/precheck-p124-thicklocal/ident_runs.sh` (the default path against a `HEAD` worktree with `precheck-speed/ident.py`). Pre-check `sweep-20261129-094937` (seed 1033).

Pass 125 (29 Nov, journal 178): PARAMS `merge_hidden` 'stack' (default; `EventsMixin._carry_hidden`), test `test_merge_stacks_hidden_crust`. Probes `outputs/planet-calibration/precheck-p125-merge/`: `merge_trace.py` (one observed replay: each merge's crust change split into hidden, ocean, sampling and fill), `run_all.py` (eight replays), `read_merge.py` (the shares against journal 178's rule).

Pass 126 (29 Nov, journal 179): PARAMS `isolated_hidden` 'keep' (default; `composition._update_rasters` pass 1), test `test_isolated_hidden_nodes_are_kept_not_refilled`. Probes `outputs/planet-calibration/precheck-p126-holes/`: `hole_trace.py` (one observed replay: each hole fill's crust by how the hole came about), `run_all.py`, `read_holes.py`.

Pass 127 (29 Nov, journal 180): no default changed. `outputs/planet-calibration/precheck-p127-layers/layered_law.py`: the column law on Earth's columns with CRUST1.0's layered crystalline density (`crust1.bnds`, `crust1.rho`), local and flexed, against pass 123's 'pressure' law (instrumented slopes, spread, thick roots).

Pass 128 (29 Nov, journal 181): no default changed. `outputs/planet-calibration/precheck-p128-start/start_inherit.py`: CRUST1.0's reliability on the stable domain against the independent Moho sets (k = √(cov/var)), the starts of 1001–1006 with the stable quantiles narrowed by k, and the L–thickness slope at the start and at 0 Myr.

Pass 129 (29 Nov, journal 182): no default changed. `outputs/planet-calibration/precheck-p129-basins/basins.py`: closed basins on Earth and the planet (priority flood), the sub-sea basin excess split into placement, frequency and depth at equal spill elevation and relief, raw and after coarsening; floors' distance from the open sea.

Pass 130 (29 Nov, journal 183): no default changed. `outputs/planet-calibration/precheck-p130-churn/`: `churn_trace.py` (one seed replayed to −40 Myr, then 40 frozen-plate steps under one arm: default, erosion off, bedrock threshold, local Airy), `run_all.py` (24 runs), `read_churn.py` (pass 129's sub-sea basins per arm against journal 183's rule).

Pass 131 (29 Nov, journal 184): no default changed. `outputs/planet-calibration/precheck-p131-dig/`: `dig_trace.py` (one seed replayed to −40 Myr, then 40 frozen steps recording the kernel's intended and the realised surface change), `run_all.py`, `read_dig.py` (each sub-sea basin's depth growth split into kernel, conversion and between-step parts).

Pass 132 (2 Dec, journal 186): PARAMS `kernel_units` 'column' (default) / 'surface' (as built; `surface._erode` → `_erode_column`; `graph_landscape.erode_and_deposit_column`, `diffuse_column`, `column_solid`, `column_bulk`, `surface_step(..., column=...)`; `shelf.shelf_step_column`); `tests/test_kernel_column.py` (in `run_sweep.PLANET_TESTS`); tests of the as-built booking in `test_plates.py` and `test_sediment_cover.py` pin 'surface'. `Kernel Units Precheck.cmd`, `Kernel Units Sweep.cmd` (root). `outputs/planet-calibration/precheck-p132-column/`: `ident/` (the default path's fingerprints against a clean `HEAD` worktree), `subsea_basins.py <arm> ...` (pass 129's sub-sea basin count for any arms, Earth beside) and `subsea_basins.txt`.

Pass 133 (2 Dec, journal 188): no default changed. `outputs/planet-calibration/precheck-p133-lpair/`: `lpair.py [arm]` (step 1: L against crystalline crust on 30–45 km crust by setting, distance band from the continent's edge × active / stable, Earth's seismic L beside the planet's; step 2: the planet's L re-paired to Earth's within-setting correlation on saved snapshots, sea re-solved, geography raw and marine; applies journal 188's rule), `levels_posthoc.py` (post hoc: the planet's L mapped onto Earth's distribution by setting), printouts `lpair.txt`, `levels_posthoc.txt`.

Pass 134 (2 Dec, journal 189): no default changed. `lpair.py` corrected (the reached correlation bisected to within 0.0005 of Earth's; water loading tested with the new term through `relayer`; an identity self-check); its printout `lpair.txt`, pass 133's kept as `lpair_pass133.txt`. `Thick Local Precheck.cmd` (root); `Thick Local Sweep.cmd` borrows from pass 132's references.

Pass 135 (2 Dec, journal 190): no default changed. `outputs/planet-calibration/precheck-p135-p4/`: `where_height.py` (the land median's rise between pass 134's arms split by class: belt, margin, interior, thin), `interior_beside.py` (the interiors' columns and the sea, both arms), `replay.py` + `run_all.py` (replays both arms on 1001–1006, checked against the sweep, and record gross removal on continental land by class and height band over the last 40 steps; `runs/`), `read_rates.py` (those rates against OCTOPUS basins in Bird's orogens; applies journal 190's rule); printouts `where_height.txt`, `interior_beside.txt`, `read_rates.txt`.

Pass 136 (3 Dec, journal 193): no default changed; trajectories of runs read once per step unchanged. `PlateSim.state()`, `elevation()` and the new `surface()` (elevation, bulk sediment, solved level) are reads; `step()` and the constructor end with `commit_surface()` (call it after changing the world or `sim.p` by hand). `tests/test_sea_level_read.py`. `outputs/planet-calibration/precheck-p136-sealevel/`: `reads.py <n> <seed> <threads> <steps> <reads per step> <out.json>` (physical fingerprint, never through `state()`; compare with `precheck-speed/compare.py`), `lag.py` (one more pure solve after every step against the committed map, then ten committed solves on the frozen state), `decomp.py` (land and water flipped by a +-1 m shift of the load level, the jump against the thermal term); the identity fingerprints `base-*` / `new-*`.

Pass 137 (3 Dec, journal 194): no default changed. PARAMS `thermal_water_rule` ('whole'; 'below' built, off) through `lithosphere.water_loaded_term`; `elevation_check` reads the run's rule; `crust_review.PREDATING` 'whole'. `Therm Water Sweep.cmd` (root). `outputs/planet-calibration/precheck-p137-thermwater/`: `flips.py <n> <seed> <steps> <out.json> <rule>` (pass 136's `decomp.py` on each rule's own trajectory), the identity fingerprints `new-*` (against `precheck-p136-sealevel/base-*`).

Pass 138 (3 Dec, journal 195): no default changed. PARAMS `dock_spread` ('trench'; 'owner' built, off) in `CrustMixin._subduction_thickening` through the new `crust_kernels.spread_to_band_owner`; `crust_review.PREDATING` 'trench'; `tests/test_dock_spread.py` and `tests/test_sea_level_read.py` (in `run_sweep.PLANET_TESTS`). `Dock Spread Sweep.cmd` (root). `outputs/planet-calibration/precheck-p138-spike/` (run from the repo root): `find.py <seed dir> <check time> <end time>` (replay, check against the snapshot, highest node per step), `trace.py` (a node stage by stage in one step), `parts.py <seed dir> <time before> <node> [dock_spread]` (`_subduction_thickening` split: arc flux, docking spread, margin shortening; for 'owner' the top node's owner band, its feeders and lone volumes), `spikes.py <sweep> ...` (snapshot spike census), `speck_kind.py <sweep>` (what the census counts), `dockgain.py <seed dir>` (the per-step largest single-node docking gain over a whole replayed run), printouts `parts-*.txt`, `dockgain-*.txt`; the identity fingerprints `new-*`.

Pass 139 (4 Dec, journal 196): PARAMS `dock_spread` 'area' adopted (`crust_kernels.spread_to_band_area` with the compiled walk `_area_groups`); `composition` keeps `dock_area_pending` beside `dock_pending`; every run books `sim.dock_stats` (stats `present.dock_stats`: largest single-node docking gain and its step, node-steps over 10 and 20 km; output only). `tests/test_dock_spread.py` has 9 tests. `Dock Area Sweep.cmd` (root; `confirm` as first argument runs only the confirmation call). `outputs/planet-calibration/precheck-p139-dock/` (run from the repo root): `dock_stats.py <control arm> <arm>...` (the docking measures per seed and against the control), `groups.py <dock.npz> [function]` (the spread's groups on saved inputs: trench pieces, band against docked area), printouts `parts-area-*.txt`, `pytest-adopted.txt`, identity fingerprints `new-*`. `precheck-p138-spike/parts.py` also saves the area rule's inputs (`<sweep>-<seed>-<time>-dock.npz`). `precheck-p94-level/level_split.py` skips an empty band on a seed (nan-mean).

Pass 140 (4 Dec, journal 197): no code changed. `outputs/planet-calibration/precheck-p140-transform/` (run from the repo root): `fixture.py [n] [steps] [speeds]` (two hemispheres on the model's own composition path: co-rotation, pure shear, opening; four orientations; created, overlapped and consumed area per step, young crust at the end; printouts `fixture-n<n>.txt` / `.json`), `growth.py [steps]` (the shear-reset crust step by step), `continent.py [steps]` (shear between two continents: ocean made, one-node holes); `fixture.py` imports as a module (`runpy.run_path(..., run_name='fixture')`).

Pass 141 (4-5 Dec, journal 198): no default changed. PARAMS `claim_rule` ('nearest'; 'coverage' built, off) in `composition._claims` through `_coverage_claims` (smoothed-mask coverage at the nine overlap points, `_sub_points` caches them) and `_read_by_own` (used by `_update_rasters`); `crust_review.PREDATING` 'nearest'; `tests/test_ownership.py` (4 tests, in `run_sweep.PLANET_TESTS`). `Ownership Sweep.cmd` (root; `confirm` as first argument runs only the confirmation call). `precheck-p140-transform/`: `fixture.py`, `growth.py`, `continent.py` read the env `CLAIM_RULE`; new `claims_proto.py` (static claim rules, one step), `coverage_proto.py` (smoothing 0-3 with the sum rule), `opening_rate.py [steps]` (opening rate over steps 11-30 and the lag); printouts `*-coverage.txt`. `outputs/planet-calibration/precheck-p141-coverage/` (run from the repo root): `young_floor.py <control arm> <arm>` (floor under 10 Myr share and new crust per snapshot, window, paired), `timing.py [steps]` (seconds per step by claim rule), identity fingerprints `new-*` / `base-*`.

Pass 142 (5 Dec, journal 199): no default changed. `composition._update_rasters` under 'coverage': a continental plate node is hidden only where the world over it is continental. `tests/test_ownership.py` has 5 tests (the ragged margin added). `Margin Keep Sweep.cmd` (root). `outputs/planet-calibration/precheck-p142-ledger/` (run from the repo root): `entries.py <control arm> <arm> [t0 t1]` (every crust-ledger entry and crust_budget term, rate per seed, paired; also run by the sweep as `reviews/entries.txt`), `trace.py <seed dir> <t_start> [steps] [rule]` (replay, then the continental nodes consumed where the world is oceanic, classed by the cell's claim and coverage; one rule per replay); printouts `entries-dev.txt`, `trace-1001-*.txt`, fixture reruns `*-coverage142.txt` beside pass 141's `p141-*`; identity fingerprints `new-*`.

Pass 143 (5 Dec, journal 200): no default changed. Under 'coverage' only: `graphops.spread_columns` (a refill spreads its continental source's column over source and filled nodes), used by `composition._update_rasters`' hole refill and `events.merge`'s seam fill; `events._merge_shares` (the weld moves the small plate's continental crust whole; `_carry_hidden` skips nodes the weld read). `tests/test_ownership.py` has 8 tests. `Refill Spread Sweep.cmd` (root). `outputs/planet-calibration/precheck-p143-events/` (run from the repo root): `events.py <seed dir> <rule> [t_end]` (whole-run replay; every continental hole refill classed by the node's state and the world cell over it; every merge split into copied, stacked, seam and other, dropped, duplicated), `setters.py <seed dir> <rule> [t_end]` (what set each refilled hole's last neighbour); printouts `events-1001-*.txt`, `setters-1001-*.txt`; fixture reruns `*-coverage143.*`; identity fingerprints `new-*`.

Pass 144 (5 Dec, journal 201): no default changed. `surface._erode` / `_erode_column` book `ocean_crust_eroded_submerged_normal_m3` (normal oceanic crust cut under the sea); `ocean_thin_net.py` prints the reading that counts it beside the unchanged veto; `precheck-speed/ident.py` drops the ledger keys named in the env `IDENT_DROP_TOTALS` before hashing (for keys added since a baseline). `outputs/planet-calibration/precheck-p144-basement/` (run from the repo root): `thin.py <rule> [steps] [speeds]` (the opening fixture with the boundary nodes thinned 10 m: world and plate deficits, deficit written by refills and new nodes), `deficit_run.py <seed> <rule> [t_end]` (full run; every writer of oceanic deficit and the erosion of normal oceanic crust under the sea, every step); printouts `thin-*.txt`, `deficit-*.txt`; identity fingerprints `new-*`.

Pass 145 (5 Dec, journal 202): no default changed. `ocean_thin_net.py` (the basement veto) counts the booked erosion of normal oceanic crust under the sea as booked (the user's decision). `Basement Read Sweep.cmd` (root).

Pass 146 (5 Dec, journal 203): `outputs/planet-calibration/precheck-p146-copy/copy_run.py <seed> <rule> [t_end]` (full run; oceanic deficit written by new nodes beyond their world cell, by hole refills, kept and removed nodes and between updates, every step, against the booked erosion of normal oceanic crust); printouts `copy-<seed>-<rule>.txt`, `check-1043-coverage.txt` (the probe on pass 144's seed to −230 Myr).

Pass 147 (5 Dec, journal 204): `outputs/planet-calibration/precheck-p147-opening/opening.py <arm dir> [seeds]` (the ridge opening budget split into length and rate and by plate pair class, micro / slab / slab-less, over a run's saved snapshots −40 … 0 Myr, against Earth on Bird's plates and CRUST1.0; plate speeds in a no-net-rotation frame); printouts `opening.txt`, `opening-results.json`.

Pass 148 (5 Dec, journal 205): `outputs/planet-calibration/precheck-p148-splits/`: `splits.py <seed dir> [t_end]` (replays a run and records every split with the margin `split_rule` 'earth' booked, its line kind and areas: `splits-seed<s>.json`), `rift_read.py <arm dir> [seeds]` (the rifted-margin instrument on the run's snapshots against the booked margin and Earth's production, per 10 Myr bin over −150 … 0 Myr, with plate births and deaths); printouts `splits-<s>.txt`, `rift_read.txt`.

Pass 149 (5 Dec, journal 207): `outputs/planet-calibration/precheck-p149-first/`: `earth_first.py [topological|rigid]` (Earth's rifted-margin production counted once: Müller et al. 2019 v2.0 age grids, rotations and topologies through pyGPlates, each margin node carried to t + 10 Ma by `TopologicalModel` or by its rigid plate; writes `earth_first[_rigid].json`, the source of `breakup.EARTH_RIFT_PRODUCTION_FIRST`), `trace_diag.py` (why rigid tracing missed nodes: deforming networks), `model_first.py <arm dir> [seeds] [--no-booked]` (the model's first readings against pass 148's booked margin and Earth's first readings), `plates_read.py <arm A> <arm B>` (continental splits, plates ≥ 1 Mkm² and floor < 10 Myr at 0 Myr, land concentration; the Rift Table Sweep's probe); identity fingerprints `base-*` (HEAD 64f291f) and `new-*`; printouts `*.txt`. PARAMS `rift_table` ('all'; 'first' built) in `events._split_events_earth` through `breakup.production_per_mkm2(t, table)`.

Pass 150 (5 Dec, journal 208): `outputs/planet-calibration/precheck-p150-flux/flux.py <arm dir> [seeds]` (the ocean's renewal rate: ridge opening flux, closing flux, NNR area-RMS plate speed and their ratio, by plate kind, window −40 … 0 Myr and every 10 Myr, against Earth on Bird's plates); printouts `flux.txt`, `flux-<sweep>.json`.

Pass 151 (5 Dec, journal 209): `outputs/planet-calibration/precheck-p151-parts/parts.py <arm dir> [seeds]` (the ridge flux per unit of plate motion split exactly into ridge length, opening share and plate speed beside ridges, by ridge class micro / slab / slab-less, against Earth on Bird's plates, window −40 … 0 Myr); printouts `parts.txt`, `mix.txt` (the opening share's class mix against within-class), `parts-<sweep>.json`.

Pass 152 (5 Dec, journal 210): `outputs/planet-calibration/precheck-p152-classes/classes.py <arm dir> [seeds]` (the ridge flux by class micro / slab / slab-less, each as length × opening share × absolute speed of the plates beside it, against Earth; imports pass 151's `parts.py`); printouts `classes.txt`, `classes-<sweep>.json`.

Pass 153 (5 Dec, journal 211): `outputs/planet-calibration/precheck-p153-trench/`: `count.py` (the speed law's trench and ridge node counts on Earth's rasterized plates, typed by the model's classifier with Bird's poles, against Bird's step lengths; the law's target speeds from each), `node_length.py [arm dir]` (one side's nodes × h against the smoothed contour of the same typed boundary, Earth and a run's 0 Myr snapshots), `contour_check.py` (per-plate contour length beside its own trench, ridge and collision nodes, against Bird); printouts `*.txt`.

Pass 154 (5 Dec, journal 212): `outputs/planet-calibration/precheck-p154-contour/replay.py <arm dir> [seeds]` (the speed law's trench, ridge and collision inputs and its target speeds on a sweep arm's saved states, read as node counts and as contour lengths; the sweep's prediction); printouts `*.txt`. PARAMS `boundary_length` ('contour' since 5 Dec; 'nodes' before) in `motion._boundary_lengths` / `_driving`, through `planet_grid.contour.plate_lengths` (the contour code moved from `planet_reviews.boundary_lengths`, which imports it). Test `tests/test_contour_lengths.py`.
Pass 155 (6 Dec, journal 214): `outputs/planet-calibration/precheck-p155-below/v3_band.py <tested v3_split.txt> <arm> <ref v3_split.txt>:<arm> ...` (the ledger veto with residual and update-share ranges pooled over default-path control sets, shares widened by 2 sd; the V3 reading from pass 155); `tower.py <seed dir> <time>` (a snapshot's highest node, its column and neighbours); `trace.py <seed dir> <check time> <end time> <node> [key=value]` (replay to a saved time, checked against its snapshot, then one node per step; an optional setting switched from that state on); printouts `trace-1001*.txt`.
Pass 156 (7 Dec, journal 215): `outputs/planet-calibration/precheck-p156-merge/save_state.py <seed dir> <time> <out.pkl>` (replay to a saved time, check, pickle the simulation; ducc0's module set aside) and `loadstate.py` (load it back; continues bit-identically); `merge_step.py <state.pkl> <node> <steps> [key=value]` (per step at one node: crust as read, before foundering, at the end, sediment, lithosphere age; each merge's columns and booked change); `merge_parts.py <state.pkl> <steps>` (a merge's volume change split into duplicate reads, unread nodes, hidden carry, seam); `carry_stack.py <state.pkl> <steps> [node]` (where the hidden carry lands). PARAMS `merge_weld` in `events._merge_conservative`; test `tests/test_ownership.py::test_merge_weld_shares_conserves_under_nearest`.
Pass 157 (7 Dec, journal 217): `outputs/planet-calibration/precheck-p157-interior/far_columns.py <arm dir> [times]` (far land >= 300 km from water by crystalline-crust bin, model against Earth: the far-low share split into crust mix and height, and per bin the column law's terms (common.py), at each time); `dyn_frozen.py <arm dir>` (the far-low share at 0 Myr with the model's dynamic topography removed, sea held or re-levelled); printouts `*-dev.txt`.
Pass 161 (7 Dec, journal 221): `outputs/planet-calibration/precheck-p161-thick/thick_bins.py <arm dir> [tag]` (continental land by crystalline bin, 45 to >= 70 km, model against Earth: area, height above the sea, the column law's terms and Earth's rest; area >= 65 / >= 70 km); `hightail.py <arm dir> ...` (land above 4 and 3 km, land p99 and p50, the largest connected area above 4 km, crust >= 65 / >= 70 km; window -40 ... 0 Myr and 0 Myr, Earth beside it; seeds by PLANET_SEEDS).
Pass 162 (9 Dec, journal 223): `outputs/planet-calibration/precheck-p162-belts/belt_budget.py <ref seed dir> <out.npz> [--from -60] [key=value ...]` (replays a sweep seed, checks it against its snapshots, then books every stage of each step that changes crust thickness: the excess volume above 50–70 km by stage, transfer split into return, events and read, and the belt nodes' stage changes, owner, surface and forward position); `run_all.py [workers]` (three arms x 1001–1006); `read_budget.py` (the rule's reading: budgets by term, rates by height, linked belts, arms paired by seed; `budget.txt`)
Pass 163 (9 Dec, journal 224): PARAMS `flow_geotherm` built ('steady' default, bit-identical; 'transient': the plates carry `cold`, `Plate.cold`, read and returned as the lithified sediment, merged, split and refilled with the crust; `crust_flow.G_AXIS`, `_flux_table_g`, `flux_table_g`, `edge_kappa_g`, `hot_subcycle_g`: the flux table's fourth axis, the warm share (T - cold) / T; `state()` adds `cold_m`) and `flow_kappa_thermal_m2_s`; `tests/test_flow_geotherm.py` (in `run_sweep.PLANET_TESTS`); `Flow Geotherm Precheck.cmd`, `Flow Geotherm Sweep.cmd`
Pass 164 (11 Dec, [journal 225](planet-layer/journal/225_2026-12-11_pass-164.md)) adds `water_load_rule=displaced` in `surface.displaced_surface` and the component measures in `planet_reviews.geography` (tests in `test_water_load.py` and `test_geography.py`). Run `Displaced Water Sweep.cmd` for development and `Displaced Water Sweep.cmd confirm` for confirmation. In `outputs/planet-calibration/precheck-p164-shore/`, `frozen.py` changes the mantle term on saved columns, `relax.py` applies one erosion step, `residual.py` checks the water solve against iteration, `slope.py` compares one Myr of crust flow with two slopes and `atlas.py <development sweep directory>` writes equal-area maps under its `reviews/` directory.
The same pass adds the optional sample limit in `planet_grid.sphere_flexure`, enabled in `PlateSim` for displaced water. The surface kernels in `graph_landscape` and `landscape_evolution` enforce the incoming sediment budget, tested in `test_graph_landscape.py`.

Pass 165 (11 Dec, [journal 226](planet-layer/journal/226_2026-12-11_pass-165.md)) tests `flow_slope=column`
in `crust_flow.py` using `deep_crust.bare_mass_gradient`. Run `Root Slope Sweep.cmd` and then
`Root Slope Sweep.cmd confirm`. Development sets `PLANET_ROOT_TRACE=1` for `scripts/root_trace.py` to
record paired flow losses in the experimental seeds' `root_flow.json` files. The plate output fields stay
unchanged. Run scripts in `outputs/planet-calibration/precheck-p165-slope/` from the repo root with the
sweep directory as argument. `loss.py`, `width.py` and `overlap.py` read the development run only.
`ranges.py` draws the endpoint comparison for either set.

Pass 166 (11 Dec, [journal 227](planet-layer/journal/227_2026-12-11_pass-166.md)) adds the
[preview workflow](planet-layer/previews.md). `Surface Preview.cmd` runs `scripts.preview_surface` on
saved production-grid columns. `Plate Preview.cmd` runs `scripts.preview_plates` for lightweight trajectory
checks. `PlateSim.commit_surface` remembers the loading level and `simulate_plates.summary` writes
`loading_sea_level_m` to stats. See `tests/test_plate_preview.py`.

Pass 167 (11 Dec, [journal 228](planet-layer/journal/228_2026-12-11_pass-167.md)) tests
`mantle_water_rule` in `sim.py` and `surface.py`. The thermal and mantle laws share
`lithosphere.submerged_increment`. Use `Mantle Water Sweep.cmd` followed by
`Mantle Water Sweep.cmd confirm`. Run the scripts in
`outputs/planet-calibration/precheck-p167-interior/` from the repository root. `track.py` follows
inland crust, `relax.py` freezes the plates during erosion and `maps.py` compares the sweep outputs.
`islands.py`, `support.py`, `convert.py` and `pairs.py` diagnose island persistence and the height
change when arcs convert. `transition_plot.py` plots the last two comparisons.

Pass 168 (12 Dec, [journal 229](planet-layer/journal/229_2026-12-12_pass-168.md)) adds the
optional `arc_load_rule` in the plate, composition, surface and evolution code. Margin
withdrawals in `crust.py` check remaining supply. Use `Arc Load Precheck.cmd`, then
`Arc Load Sweep.cmd` and `Arc Load Sweep.cmd confirm`. Development measurements use
`scripts/arc_trace.py`. The [branch preview](planet-layer/previews.md) uses
`Branch Preview.cmd`, `scripts/preview_branch.py` and `scripts/plate_checkpoint.py`.
See `tests/test_arc_load.py`, `test_breakup_match.py` and `test_plate_checkpoint.py`.
In `outputs/planet-calibration/precheck-p168-arc/`, pass the development sweep path to
`jumps.py`, `persistence.py`, `release.py`, `histories.py`, `interior.py` and `smooth.py`.
Use `arc_maps.py` with either sweep for maps or both for a paired chart. `bounds.py 2001`
replays the column that ran out of crust.

For the [Earth-only atlas](../outputs/earth-atlas/index.html), run
`.venv\Scripts\python.exe -m scripts.earth_atlas` from the project root.
The standalone file embeds all 109 original 1° PALEOMAP dates from 540 Ma to
today in their native frame, including 390.5 and 385.2 Ma. It uses the same
cell averages and elevation bands as Earth History. No simulation files are needed.

Pass 169 (12 Dec, [journal 230](planet-layer/journal/230_2026-12-12_pass-169.md)).
`Earth History.cmd` builds `outputs/earth-history/index.html` and `comparison.png` with
`scripts/earth_history.py`, the adjacent HTML template and `scripts/earth_drift.py`.
Uses the local 1° PALEOMAP grids, Müller v2.0 updated model and age grids, pyGPlates,
h5py and the six pass 164 development runs. Override with `--arm PATH --out PATH`.
`outputs/planet-calibration/precheck-p169-earth/reverse.py` checks child plates,
deforming networks and the share of continental crust on the largest host plate.
`python -m scripts.sweep_storage` is a read-only inventory of October and November
2026 snapshots, excluding linked files with any protected name. It saves a CSV
under `outputs/storage`. The default preserves the final 40 Myr, `--recent five`
keeps 5 Myr intervals there, and `--recent none` keeps only 50 Myr spacing
throughout. All three preserve the present. Tests in `tests/test_earth_history.py`
and `tests/test_sweep_storage.py`.

Pass 170 (12 Dec, [journal 231](planet-layer/journal/231_2026-12-12_pass-170.md)).
`Plate Origins.cmd` runs all three start experiments into a new `outputs/plate-origins-*` directory
(about an hour here, including an existing verified pass 168 cache). Requires the pass 169 inputs
and a successful `Branch Preview.cmd build`. `scripts/historical_start.py` makes the 250 Ma grid
and initial velocities. `scripts/plate_origins.py` performs the warm restarts and the Earth runs.
Use `python -m scripts.origin_report --out PATH --atlas PATH/reference` to rebuild the offline
viewer, maps, sensitivity figure and tables without rerunning the simulations. These compact
diagnostic outputs are unsuitable for borrowing into production sweeps. The shared elevation
stops live in `scripts/simulate_plates.py`. Tests in `tests/test_plate_origins.py`.

Pass 171 (12 Dec, [journal 232](planet-layer/journal/232_2026-12-12_pass-171.md)).
`Earth Start.cmd` runs one 250 Myr Müller start at n = 217 with the current physics, two threads,
the pass 170 random seed and unperturbed initial velocities. Requires the local Müller and PALEOMAP
files, h5py and pyGPlates. No sweep or restart cache needed. Each invocation writes a new folder
under `outputs/earth-start-*` unless given `--out NEW_FOLDER`.

- `Earth Start.cmd --initial-only` builds the starting map and comparisons in about ten seconds.
- `Earth Start.cmd --arm water_load_rule=column` demonstrates how to test a parameter change.
  The launcher accepts the same scalar overrides as Plate Preview except for the replaced start rules and water inventory.
- `Earth Start.cmd --from-run outputs/plate-origins-170` rebuilds the full report from saved
  central maps. Also accepts a previous full Earth Start directory.
- `scripts/earth_start.py` writes `start.png` and `terrain.json`, plus the offline `index.html` for
  full histories. Raw and marine measures use the 1° and 3° grids. Since pass 179, `land_errors`
  reports missed land, extra land and their sum as percentages of the globe at the original sea levels.
  `planet_reviews.atlas_terrain` adds 1° raw and marine first and last maps to regular sweep reviews.
  `tests/test_earth_start.py` checks the measurements and launcher. The one-off frozen surface test
  is in `outputs/planet-calibration/precheck-p171-earth/columns.py`.

Pass 172 (12 Dec, [journal 233](planet-layer/journal/233_2026-12-12_pass-172.md)).
Both `Earth Start.cmd` and `Plate Origins.cmd` now start the historical members with
continental crust inferred from the 250 Ma PALEOMAP relief. `--independent` restores the
pass 170 initialization without ancient heights. Each new experiment stores the inferred
crust and convergence diagnostics in `relief.npz`. The same crust is used for all velocity
variants. `scripts/earth_relief.py` solves with baseline physics even when an Earth Start
`--arm` changes the surface response. Score predictions after initialization.

### Earth Start relief registration

Pass 208 adds two optional methods for aligning the initial relief to the plate model
([evidence](planet-layer/journal/270_2026-12-14_pass-208.md)). For `Earth Start.cmd` and
`Earth Motion.cmd`, use `--relief-frame africa` for one rigid rotation or
`--relief-frame smooth` for bounded local corrections from continental plate matches.
Use the original crust mask. The flags affect rank locations during the first inversion
only. They leave the water inventory, motion, sediment and mantle histories unchanged
at setup. Omit them to reproduce the ordinary start. Saved crust can be replayed
without the registration files. The regular reports keep Earth in its original frame.

For a new installation, extract `PALEOMAP_PlateModel.rot` and `PALEOMAP_PlatePolygons.gpml`
from the global plate model folder of [EarthByte's Scotese PaleoAtlas v3 archive](https://www.earthbyte.org/paleodem-resource-scotese-and-wright-2018/)
directly into `data/ScoteseAtlas208/`. Only the first file is needed for the Africa method.
The smoothed method also uses the Müller 2019 v2.0 static polygons.
Run `Earth Start.cmd --initial-only --relief-frame smooth` for the initial check.
`scripts/earth_frame.py` computes the sampling directions. The method, hashes and
diagnostics are recorded under `relief.frame` in `initial.json` and in the saved fit.

`Earth Start.cmd --replay` runs a paired 250 to 240 Ma test with free and prescribed rotations.
`scripts/earth_replay.py` checks topology and motion, saves the maps and writes `replay.png`
and `replay.json`. The short paired test ends at the first change in reconstructed plate IDs.
Scripts under
`outputs/planet-calibration/precheck-p172-earth/` test sediment placement, the first
ten free steps and historical motion coverage. Run them from the root with `PYTHONPATH=.`.

### Historical motion and mantle history

From [pass 209](planet-layer/journal/271_2026-12-14_pass-209.md) onward, only
slab flow and hotspot swells supply dynamic topography. A fresh start has
an empty slab record unless given `--slabs RECORD`. The starting cover uses
the stable Earth regression. Rebuild the initial crust and checkpoints for
new runs. Reports can still display saved historical maps. To replay pass
208 or run its old mantle experiments use revision `1b0d94a`.

Try `Earth Start.cmd --replay --arm flow_power=bounded` to limit each
degree to its raw power or calibrated power, whichever is lower.
The [pass 210 timeline](../outputs/earth-response-210/index.html) compares
this trial with the existing measured response on prescribed Earth.
[Reproduction and results](planet-layer/journal/272_2026-12-14_pass-210.md)
include the inherited-record checks and generated starts.

For the [pass 211 physical trial](planet-layer/journal/273_2026-12-14_pass-211.md)
use `--arm flow_power=physical` with a fresh start. This pairs confirmed
oceanic losses with local converging trenches and uses unscaled Stokes
stress and velocity. The earlier `flow` option keeps the boundary flux
estimate. Do not switch sources on a populated record. The
[full prescribed timeline](../outputs/earth-response-211/index.html)
compares the physical trial with both controls.

For the apparent mid-run displacement in the pass 211 maps,
use [the geography comparison](../outputs/earth-geography-213/index.html).
[Pass 213](planet-layer/journal/275_2026-12-14_pass-213.md)
keeps both maps fixed for layer switching and checks the simulated
continental footprint against Müller ocean-age grids. A separate
static diagnostic tests the rotation between the source frames.

The [boundary timeline](../outputs/earth-boundaries-212/index.html)
isolates plate contacts for all three pass 211 histories. Use the
199 Ma transfer button to see the extra southern interior boundaries
appear in a single step. [Pass 212](planet-layer/journal/274_2026-12-14_pass-212.md)
has the two-way location checks and controlled reruns.

[Pass 214](planet-layer/journal/276_2026-12-15_pass-214.md)
compares the two changes in [one timeline](../outputs/earth-motion-214/index.html).
Use **Compare as layers** for the 150 Ma alignment, then **Plate boundaries**
at 190 Ma to see the southern loops. Toggle the material grids separately.
New Earth Motion reports offer an aligned Earth reference if the companion
PaleoAtlas v3 rotation file is installed. The map samples PALEOMAP through
Africa’s rotation in both models. Statistics and the printable comparison
retain native coordinates. This display choice is independent of
`--relief-frame`, which changes the 250 Ma inversion.

[Pass 231](planet-layer/journal/293_2026-12-16_pass-231.md) adopts partial flow at
660 km with physical slab supply for both members of a fresh `Earth Motion.cmd`
pair. Standalone Earth Start and generated worlds keep their own defaults.
The prescribed driver preserves the donor grid at plate
birth and uses the transported plate assignment for the boundary solver.
After 240 Ma check `material_plate_id` separately from `plate_id` in its
snapshots. Use the saved policy for checkpoint verification.

On retirement, continental columns move to vacant sites. Remaining material
keeps its own grid under the successor's rotation. Enclosed continental gaps
share their source's volume. The low-level `scripts.earth_forced` driver
inherits physics from the selected start. For fresh runs with physical partial
flow it enables `--advect-domains` automatically. Standard fresh prescribed
runs also use [incoming ocean contacts](planet-layer/journal/302_2026-12-16_pass-240.md).
Exposed ocean coverage is measured before burial. An overlap with existing
ocean can read nearby material without creating another transferable column.
The slab lookup checks for ocean entering beneath the overriding continent
during the confirmation period. This prescribed policy is saved in the
checkpoint and recorded as `crossing_rule=incoming`. The free trajectory,
Earth Start inversion and restored historical policies stay unchanged.
Use these controls for comparisons.

- [Pass 268](planet-layer/journal/331_2026-12-18_pass-268.md) tests [time refinement, the sources of lateral motion and gravity sensitivity](../outputs/planet-calibration/precheck-p268-forcing/).
- [Pass 269](planet-layer/journal/332_2026-12-18_pass-269.md) tests [density, trench coverage and gravity from deep slab motion](../outputs/planet-calibration/precheck-p269-density/).
- [Pass 270](planet-layer/journal/333_2026-12-18_pass-270.md) audits [deep slab volume and heat](../outputs/planet-calibration/precheck-p270-inventory/). The [maps and gravity comparison](../outputs/earth-inventory-270/capacity.png) show basal overfilling and matched finite-volume trials.
- [Pass 271](planet-layer/journal/334_2026-12-18_pass-271.md) compares [transport, composition and spin-up](../outputs/planet-calibration/precheck-p271-transport/). See the [test comparison](../outputs/earth-transport-271/tests.png) and [Cimmerian front matches](../outputs/earth-transport-271/fronts.csv).
- [Pass 272](planet-layer/journal/335_2026-12-18_pass-272.md) tests [slab transport and trench timing](../outputs/planet-calibration/precheck-p272-limiter/). See [East Asia and flow](../outputs/earth-limiter-272/comparison.png) and [global trench ages by depth](../outputs/earth-limiter-272/trenches.png).
- [Pass 273](planet-layer/journal/336_2026-12-18_pass-273.md) uses [three trench histories and tagged thermal transport](../outputs/planet-calibration/precheck-p273-basins/) to separate [geography from slab age](../outputs/earth-basins-273/farallon.png).
- [Pass 267](planet-layer/journal/330_2026-12-18_pass-267.md) tests [volume displacement and mantle transport](../outputs/planet-calibration/precheck-p267-displacement/).
- [Pass 266](planet-layer/journal/329_2026-12-18_pass-266.md) tests [core heat, returning cold material and limits on the gravity fit](../outputs/planet-calibration/precheck-p266-plumes/).
- [Pass 265](planet-layer/journal/328_2026-12-18_pass-265.md) traces [mantle memory and regional density errors](../outputs/planet-calibration/precheck-p265-memory/).
- [Pass 264](planet-layer/journal/327_2026-12-18_pass-264.md) tests [inherited mantle, slab resistance and boundary stress](../outputs/planet-calibration/precheck-p264-strain/).
- [Pass 263](planet-layer/journal/326_2026-12-18_pass-263.md) tests [mantle transmission, transport and the zonal geoid](../outputs/planet-calibration/precheck-p263-transmission/).
- [Pass 262](planet-layer/journal/325_2026-12-18_pass-262.md) tests [heat exchange and the sources of slab motion](../outputs/planet-calibration/precheck-p262-exchange/).
- [Pass 261](planet-layer/journal/324_2026-12-18_pass-261.md) adds [coupled slab transport](../packages/planet-tectonics/src/planet_tectonics/slab_transport.py).
  The [scripts](../outputs/planet-calibration/precheck-p261-drift/) compare 44 histories
  and trace material returning from below 2,500 km.

- [Pass 260](planet-layer/journal/323_2026-12-18_pass-260.md) isolates the gravity
  error at 1,700–2,500 km. The [scripts](../outputs/planet-calibration/precheck-p260-margins/)
  test weak margins, transition physics, basal heat and the work of sinking slabs.

- [Pass 259](planet-layer/journal/322_2026-12-18_pass-259.md) measures traction,
  dissipation and thermal phase displacement. The [scripts](../outputs/planet-calibration/precheck-p259-work/)
  compare plate work with buoyancy on Earth and generated seed 1001.

- [Pass 258](planet-layer/journal/320_2026-12-18_pass-258.md) tests the effects of the
  660 km boundary law and plate motion on Farallon paths, geoid and relief.
  The [scripts](../outputs/planet-calibration/precheck-p258-boundary/) separate
  present stresses from the effects of 250 Myr of transport.

- [Pass 257](planet-layer/journal/319_2026-12-17_pass-257.md) traces Farallon
  into the deep tropical Atlantic. The [scripts](../outputs/planet-calibration/precheck-p257-far/)
  compare independent paths, dated trench observations, two mantle frames
  and the effects of older and younger slabs on eastward flow.

- [Pass 256](planet-layer/journal/318_2026-12-17_pass-256.md) separates
  Izanagi descent from the global gravity error and traces the Atlantic
  sign reversal to concentrated Farallon material. The
  [scripts](../outputs/planet-calibration/precheck-p256-iz/) verify the
  original trench pair after changes of cover in prescribed Earth.

- [Pass 255](planet-layer/journal/317_2026-12-17_pass-255.md) tests Izanagi
  descent at finer resolution and traces the northern Pacific anomaly by age.
  The [scripts](../outputs/planet-calibration/precheck-p255-resolution/) check
  the flow kernels, reconstructed stages, topology and floor ages.

- [Pass 254](planet-layer/journal/316_2026-12-17_pass-254.md) separates the effects
  of early descent and later flow on old Izanagi in two Earth histories.
  The [scripts](../outputs/planet-calibration/precheck-p254-switch/) also compare
  the 79 Ma upper plate with the reconstructed deforming network.

- [Pass 253](planet-layer/journal/315_2026-12-17_pass-253.md) tests pressure
  at 660 km and traces the deep degree-four pattern to individual trenches.
  The [scripts](../outputs/planet-calibration/precheck-p253-pressure/) check
  the old Izanagi trajectory and identify the sources driving its return flow.

- [Pass 252](planet-layer/journal/314_2026-12-17_pass-252.md) follows first passage
  and lateral escape beneath North America. The [scripts](../outputs/planet-calibration/precheck-p252-transit/)
  compare delayed and thermal resistance at 660 km, audit transport and check
  overlapping polar samples against the reconstructed trenches.

- [Pass 251](planet-layer/journal/313_2026-12-17_pass-251.md) crosses the surrounding
  slab histories, traces vertical transport and checks earlier seafloor maps.
  The [scripts](../outputs/planet-calibration/precheck-p251-sinking/) keep estimated ages
  separate from mapped E3 inputs and compare regional depth profiles with seismic data.

- [Pass 250](planet-layer/journal/312_2026-12-17_pass-250.md) checks slab paths against
  Slab2 and reconstructed trenches. The [scripts](../outputs/planet-calibration/precheck-p250-paths/)
  separate travel before and after 660 km and exchange the Laramide input
  between two mantle histories to identify what controls its final depth.

- [Pass 249](planet-layer/journal/311_2026-12-17_pass-249.md) traces slab motion by
  burial date and depth. The [E3 importer](../outputs/planet-calibration/precheck-p49-e3/trenches.py)
  recovers unique plate pairs obscured by slab outlines. The [replays](../outputs/planet-calibration/precheck-p249-drivers/)
  keep the archived and repaired histories separate and test mantle resistance.

- [Pass 248](planet-layer/journal/310_2026-12-17_pass-248.md) replays
  Müller 2022 trench inputs before 250 Ma in the closed diffusive mantle.
  The [tracing scripts](../outputs/planet-calibration/precheck-p248-inheritance/)
  follow the recorded transfers backwards to dated plate pairs, separate
  their drivers of eastward movement and compare the deep North American
  anomaly with Smean2 and S40RTS.
- [Pass 247](planet-layer/journal/309_2026-12-17_pass-247.md) compares
  radial viscosity profiles, slab paths and core heating on prescribed
  Earth. The [thermal experiments](../outputs/planet-calibration/precheck-p247-basal/)
  close the bottom of the transport grid and separate errors in deep
  density magnitude and geographic pattern against two seismic models.
- [Pass 246](planet-layer/journal/308_2026-12-17_pass-246.md) tests
  temperature-dependent slab viscosity and its horizontal mean with the
  same trench histories. The [experimental scripts](../outputs/planet-calibration/precheck-p246-viscosity/)
  separate stress from transport, attribute gravity changes by depth
  and apply the calculated mantle response from 42 Ma on prescribed Earth.
- [Pass 245](planet-layer/journal/307_2026-12-17_pass-245.md) tests joint
  radial and lateral mantle flow and the compensating volume displaced
  by each buried slab. The [experimental scripts](../outputs/planet-calibration/precheck-p245-mantle/)
  include fixed histories, matched trench cohorts, numerical checks and a
  coupled 42 Ma local-contact replay. No production switch or new checkpoint.
- [Pass 244](planet-layer/journal/306_2026-12-17_pass-244.md) compares
  complete local, junction and variable-sinking histories against the same
  prescribed Earth control. The [diagnostic scripts](../outputs/planet-calibration/precheck-p244-gravity/)
  trace the geoid difference back to dated subduction and test deep flow,
  surface velocities and seismic density estimates. The variable-sinking
  checkpoints require the experimental transport step. No launcher changes.
- [Pass 243](planet-layer/journal/305_2026-12-16_pass-243.md) adds experimental
  `--param claim_rule=local` in `scripts.simulate_plates` and
  `--arm claim_rule=local` in Earth Start or Earth Motion. It uses the same
  solver in generated, free and prescribed runs. Each step reconstructs
  the local boundary from current motions and prior contacts. It needs
  ring normals. Leave `--contact-rule` at `raster` when using this option.
  The solver needs no Earth boundary files. Earth Motion still uses its
  usual inputs to prescribe the motion itself. `Contact Baseline Sweep.cmd`
  runs the six current controls. `Local Contact Sweep.cmd` compares local
  contacts with a checked control from that baseline.
- [Pass 242](planet-layer/journal/304_2026-12-16_pass-242.md) adds
  `--contact-rule geometry` for the prescribed arm with incoming crossings
  and standard host transfers. It combines `trench` (infer which motion
  carries the same local trench) and `transform` (read existing ocean
  across a moving seam). Select either separately for diagnosis.
  `--contact-rule continuity` adds continued burial where a previously
  matched ocean column and its cover still overlap and converge.
  `--contact-rule junction` also uses attachment to break tied ocean votes.
  All four treatments are experimental. The default `raster` keeps the pass 240 contact decisions.
  Geometry needs pyGPlates
  and the same local Müller topology used to prepare the stages. Only
  validation uses the reconstructed polarity and age grids after the start.
- `--crossing-rule material` restores the pass 231 coverage and crossings.
- `--crossing-rule material --arm claim_rule=footprint` keeps the measured
  area but uses only visible trenches. The arm override also affects free motion.
- `--weld-continents` restores the pass 230 handovers and refills.
- `--arm mantle_interface=open --advect-domains --weld-continents` restores
  the pass 228 physical control with lagged water.
- `--arm flow_power=measured --no-advect-domains` restores the earlier launcher defaults.

[Pass 215](planet-layer/journal/277_2026-12-15_pass-215.md)
compares [two full physical runs](../outputs/earth-crossings-215/index.html)
against the pass 214 physical control. With `--advect-domains` and
`--arm flow_power=physical`, new runs identify the two actual material
grids and match them to a nearby closing trench. Use
`--crossing-rule domain` for the pass 214 crossing rule or
`--crossing-rule burial` to also check during continuous burial.
Only confirmed removals feed the mantle.

`Earth Motion.cmd --out outputs/earth-motion-example` starts a new paired
250 Myr diagnostic. Use `--workers 3` to reduce concurrent reconstruction
workers. `Earth Motion.cmd --report outputs/earth-motion-example` rebuilds
only the comparison. The original free atlas stays in the root. Open
`comparison/index.html` for three synchronized maps, graphs, motion
caveats and integrity warnings. The printable version is `comparison.png`.
`metrics.json` has raw and marine terrain, score dates, motion coverage
and material checks. The simulations share the 250 Ma start. Neither
reads later terrain or seafloor ages during evolution.

- `scripts/earth_motion.py` runs the pair and prepares the offline atlas.
  The first ten steps use the same rigid rotations as `--replay`.
  Both prescribed drivers now suppress the simulator's detached-piece welds.
- `scripts/earth_stages.py` resolves every later one-Myr departure stage
  from Müller 2019 v2.0. `scripts/earth_forced.py` drives the existing solver
  and logs approximation and transfer errors in `forced/history.jsonl`.
  The boundaries prescribe changes in plate membership. Overlapping material can remain on its old host.
  Since [pass 223](planet-layer/journal/285_2026-12-15_pass-223.md), `scripts/earth_network.py`
  uses the stage velocities to choose among bordering rigid motions in deforming regions.
  The default is `--network-rule persist`. For historical comparisons, pass `--network-rule nearest`
  to `Earth Motion.cmd` or `python -m scripts.earth_forced` on a fresh run.
  Verification reads the checkpoint's rule, with nearest for older saves.
  The pass 223 comparison script is `outputs/planet-calibration/precheck-p223-network/verify223.py`.
- To prepare a separate prior, put `optimisation/1000_0_rotfile_MantleOpt.rot`
  and `Topologies/` from the [v1.2.4 plate archive](https://zenodo.org/records/13636799)
  under `data/Muller2022/`. Use the
  [mantle-frame age grids](https://repo.gplates.org/webdav/PlateModel_Age_SR_Grids/Muller_etal_2022_SE/v1.2/Muller_etal_2022_SE_mantle-ref-frame-oceanic-crustal-agegrids_v1.2/)
  named `Muller2022_SEAFLOOR_AGE_grid_500.0Ma.nc` etc. Store 500 to 250 Ma
  every five Myr as `500.nc` through `250.nc` there. Total download 55.8 MB.
- Run `.venv\Scripts\python.exe -m scripts.earth_mantle outputs/earth-motion-example`
  once per source run. This requires its `initial.npz` and creates a new
  `prehistory/` folder. Pass `--slabs outputs/earth-motion-example/prehistory/slabs.npz`
  to either launcher on a new run. Start with `Earth Start.cmd --replay`.
  Crust is inferred again in the presence of this mantle. The old slab
  record is experimental. A rotated control improved early median height
  as much as the aligned case. See [pass 173](planet-layer/journal/234_2026-12-12_pass-173.md).
- The pass 174 background switch was retired in pass 209. The two historical
  paths in the [experiment](planet-layer/journal/235_2026-12-12_pass-174.md)
  use `residual.py`, `long.py` and `report.py` in
  `outputs/planet-calibration/precheck-p174-drowning/`. The journal
  lists the replay, peak, modern interior and surface checks there.
  `earth_trace.py` uses a separate checkpoint version for prescribed
  plate membership. `planet_tectonics.composition._strain_debit`
  handles continental losses during material return. See
  `tests/test_return_material.py`, `test_earth_motion.py` and `test_plate_checkpoint.py`.
- Pass 175 adds optional prescribed checkpoints to `Earth Motion.cmd`.
  For example, add `--checkpoints 130 51` to save two departure states
  under `forced/`. Valid ages are 240–1 Ma. No restarts by default.
  From the project virtual environment, verify an existing run with
  `python -m scripts.earth_forced outputs/earth-motion-example --verify-from 51`.
  The default endpoint is today. Add `--years 204` to stop at 46 Ma
  (204 Myr elapsed since 250 Ma). This reads the original checkpoints,
  maps, stage rasters and history without writing to the run.
  Use `scripts.earth_forced.resume(root, 51)` after verifying.
  Regenerate with the same solver revision. Input hashes do not cover code.
  The atlas now also reports pre-erosion maxima for new histories.
  [Pass 175](planet-layer/journal/236_2026-12-12_pass-175.md) gives the
  prescribed merger and common-crust tests in
  `outputs/planet-calibration/precheck-p175-interior/`.
- Pass 176 adds `--separate-grids` to `Earth Motion.cmd` and
  `python -m scripts.earth_forced`. This experimental prescribed
  option keeps retiring material that cannot transfer into vacant
  cells and chooses its rotation by remaining exposed area. It can
  more than double the number of grids. The atlas reports the
  maximum number of extra grids. Checkpoint verification reads
  the saved policy automatically. The pass 231 default keeps continental
  grids on their main successor and still welds retiring ocean-only grids.
  [Pass 176](planet-layer/journal/237_2026-12-12_pass-176.md)
  describes the replays and isolated collision deposits in
  `outputs/planet-calibration/precheck-p176-retirement/`.
- Pass 177 compares delayed burial and three ways of sharing
  collision volume on the existing receiving plate. The probes
  in `outputs/planet-calibration/precheck-p177-collisions/`
  use the mature development cache and pass 176 welded Earth
  restart. See [the experiment](planet-layer/journal/238_2026-12-12_pass-177.md)
  for commands, control checks and limits. No solver defaults changed.
- Pass 178 adds an offline land comparison at `outputs/earth-land-178/index.html`.
  The timeline switches between raw and marine readings, matching
  dry area and minimizing geographic disagreement on frozen relief.
  `outputs/planet-calibration/precheck-p178-land/` holds the atlas
  generator, sectional replays, moving samples, mask comparisons
  and surface experiments. See [run order and required inputs](planet-layer/journal/239_2026-12-12_pass-178.md#reproduction).

Pass 179 (12 Dec, [journal 240](planet-layer/journal/240_2026-12-12_pass-179.md)).
`Earth Start.cmd --replay --reconcile-coasts` and `Earth Motion.cmd --reconcile-coasts` test an
experimental initial crust mask. Use `--initial-only` in place of `--replay` for the first map.
The default retains Müller ocean ages. The experiment exchanges equal areas of crust using only the
250 Ma relief. The resulting ages and gaps are in `initial.npz`. The `coast_fit` entry in
`initial.json` describes discarded ocean coverage and extrapolation distances. The modern control,
alternative fits, water checks and maps are in `outputs/planet-calibration/precheck-p179-start/`.
Run `starts.py`, `motion.py`, `score.py`, `emergence.py` and `maps.py` from the repo root with
`PYTHONPATH=.` into a fresh `outputs/earth-start-179` using pass 173's baseline.

Pass 180 (12 Dec, [journal 241](planet-layer/journal/241_2026-12-12_pass-180.md)).
`Earth Start.cmd --replay` now writes `lowlands.png` on each paired ten-Myr run. The maps
show original locations classified by final height on their moving plate. `scripts/earth_lowlands.py`
writes `free-lowlands.npz` and `prescribed-lowlands.npz` with native raw and marine codes
(0 water, 1 other land, 2 flooded, 3 still low, 4 rose, 5 unmatched). Each run's `lowlands`
entry in `replay.json` reports areas and paired medians. Use `tests/test_earth_lowlands.py`
for the path and reporting checks. `outputs/planet-calibration/precheck-p180-lowlands/`
contains the height, sea, overlap and mantle diagnostics.

Pass 181 (12 Dec, [journal 242](planet-layer/journal/242_2026-12-12_pass-181.md)).
`Earth Start.cmd --replay --reconcile-coasts motion` uses the 250 Ma plate geometry and initial
Euler vectors to exclude new continental sites projected to collide. Add
`--slabs outputs/earth-history-173/prehistory/slabs.npz` for the inherited version tested here.
`Earth Motion.cmd` accepts the same coast option. The bare flag or explicit `full` still runs
the pass 179 experiment. Neither option is on by default. Both experimental masks produced
excessive peaks in longer prescribed tests. See `scripts/earth_relief.py`, `scripts/historical_start.py`
and `outputs/planet-calibration/precheck-p181-coasts/` for the implementation and diagnostics.

Pass 182 (12 Dec, [journal 243](planet-layer/journal/243_2026-12-12_pass-182.md)).
`Earth Start.cmd --replay --reconcile-coasts attached` adds a same-plate dry connection
test to the motion check. `Earth Motion.cmd` accepts the same option. To reproduce the
inherited test, add `--slabs outputs/earth-history-173/prehistory/slabs.npz`. The default,
bare flag, `full` and `motion` commands retain their meanings. Internally
`historical_start.prepare` takes `coast_method` in place of the earlier `screen_motion`
boolean. The metadata records total protected area and the subset excluded for lack of a
dry path. See `outputs/planet-calibration/precheck-p182-ridge/` for transfer tracing,
controlled experiments and the two maps.

Pass 183 (12 Dec, [journal 244](planet-layer/journal/244_2026-12-12_pass-183.md)).
The mean-start background diagnostic was retired in pass 209.
Run `read.py attached 210` under `outputs/planet-calibration/precheck-p183-relief/`
after its `history.py` to repeat surface comparisons on one saved state.

Pass 184 (12 Dec, [journal 245](planet-layer/journal/245_2026-12-12_pass-184.md)).
`scripts.earth_relief.infer_aligned` shares the historical solver and accepts native grid
heights where the reference and material are in the same frame. Modern static comparison
under `outputs/planet-calibration/precheck-p184-modern/` uses `predict.py` and `columns.py`
before `score.py`, `maps.py` and `matched.py`. Reuses the pass 122 Moho cache. No sweep needed.

Pass 185 (12 Dec, [journal 246](planet-layer/journal/246_2026-12-12_pass-185.md)).
`planet_earth.heat_flow` reads IHFC release 2024 v2026.03, grouping onshore parent
measurements into one-degree medians. The modern deformation experiment under
`outputs/planet-calibration/precheck-p185-history/` uses the pass 184 references.
Run `track_columns.py`, `forward.py` and `measure.py` before the sensitivity scripts.

Pass 186 (12 Dec, [journal 247](planet-layer/journal/247_2026-12-12_pass-186.md)).
`outputs/planet-calibration/precheck-p186-arcs/` compares reconstructed arc exposure,
reported NAVDAT ages and the mapped Laramide slab against pass 185. See the journal
for the order of the four replays. The manifest records the 2007 NAVDAT snapshot.

Pass 187 (12 Dec, [journal 248](planet-layer/journal/248_2026-12-12_pass-187.md)).
`outputs/planet-calibration/precheck-p187-slabs/` separates the Müller flat-slab
polygons from trench statistics. `paths.py` reconstructs the regional columns,
`trench.py` integrates retreat and `evaluate.py` scores space and timing.
`repair.py` repeats the affected pass 186 calculations with cleaned trenches.
`diagnose.py` separates errors along and across the margin. `maps187.py` draws
`outputs/earth-slabs-187/coverage.png` at modern material positions.

Pass 188 (12 Dec, [journal 249](planet-layer/journal/249_2026-12-12_pass-188.md)).
`outputs/planet-calibration/precheck-p188-depth/` samples the pinned USGS Slab2 grids.
Run `depths.py` and `overlap.py` on pass 187 paths. `depths.surface` also reads Central America.

Pass 189 (12 Dec, [journal 250](planet-layer/journal/250_2026-12-12_pass-189.md)).
`outputs/planet-calibration/precheck-p189-incoming/` uses Bird trench steps and the two
Blue Habitats layers. Run `incoming.py`, `association.py` and `reach.py` for the modern
cross-sections and along-margin checks in `outputs/earth-incoming-189/`.

Pass 190 (12 Dec, [journal 251](planet-layer/journal/251_2026-12-12_pass-190.md)).
`outputs/planet-calibration/precheck-p190-buried/` uses pass 189 normals and the Müller v2
rotation and age files. `parcel.py` reconstructs the entry estimates, `compare190.py`
and `selection.py` measure coverage and associations. `summary_map.py` plots passes 188–190.

Pass 191 (12 Dec, [journal 252](planet-layer/journal/252_2026-12-12_pass-191.md)).
`outputs/planet-calibration/precheck-p191-upper/upper.py` compares CRUST1.0 class ages, Bird
orogens and the modern Earth Start distance prior on pass 189 profiles.

Pass 192 (12 Dec, [journal 253](planet-layer/journal/253_2026-12-12_pass-192.md)).
`Lake Capacity Sweep.cmd` runs fresh linear and exact development worlds.
Pass `probes` and the printed sweep directory for the extra integrity and height checks.
In `outputs/planet-calibration/precheck-p192-lakes`, run `capacity.py` with the root on
PYTHONPATH for the pass 164 frozen check. Run `pairs.py SWEEP_DIR` with the two
`earth-p192-{linear,exact}` historical folders alongside it to verify starting fields
and read land heights. Surface Preview accepts `--erode --arm lake_fill_rule=exact`.
New development reference `sweep-20261212-212628/lake_fill_rule-exact`.

Pass 193 (13 Dec, [journal 254](planet-layer/journal/254_2026-12-13_pass-193.md)).
In `outputs/planet-calibration/precheck-p193-motion`, run `basins.py` then `signs.py`
for the six-world lowlands and `datum.py` for the level split. `overdraw.py` reproduces
the 6 Ma stop. `funded.py ROOT funded` verifies the repaired replay and its restart.
`vacancies.py` and `peak.py` trace the prescribed search and material returned at a merger.
The independent identities are in `identity.py`.

Pass 194 (13 Dec, [journal 255](planet-layer/journal/255_2026-12-13_pass-194.md)).
`Earth Motion.cmd --arm KEY=VALUE --checkpoints 130 85 51` runs the same settings
on free and prescribed paths. `--report DIR --forced-folder NAME` writes a separate
`comparison-NAME` atlas. `precheck-p194-host/compare.py` audits alternatives on
identical transfer calls, `score.py` compares reports, and `thin.py` and `limits.py`
trace very thin and tall material. New Earth Start records include the effective settings.

Pass 195 (13 Dec, [journal 256](planet-layer/journal/256_2026-12-13_pass-195.md)).
`Lake Trapping Sweep.cmd` runs fresh exact and coupled arms. Run with
`probes SWEEP_DIR` to add ledger and terrain checks. In `precheck-p195-trapping`,
`starved.py` checks channel equations, `paired.py` verifies inputs, `free.py` and
`late.py` replay a historical warning, and `emergence.py`, `atlas.py` and `paths.py`
separate land and median changes by motion model.

Pass 196 (13 Dec, [journal 257](planet-layer/journal/257_2026-12-13_pass-196.md)).
In `outputs/planet-calibration/precheck-p196-weld`, `balance.py` computes a
conservative redistribution along a connected source graph. `uniform.py`
checks the geometry. `events.py ROOT complete selected` measures its impact
at three recorded prescribed plate retirements.

Pass 197 (13 Dec, [journal 258](planet-layer/journal/258_2026-12-13_pass-197.md)).
`outputs/planet-calibration/precheck-p197-direct/direct.py ROOT complete NAME`
replays two direct assignment variants before the majority weld. Use
`recurrence --long` for ten steps from each checkpoint. `read.py` summarizes
the saved records. `returning.py` accounts for the 78 Ma peak.

Pass 198 (13 Dec, [journal 259](planet-layer/journal/259_2026-12-13_pass-198.md)).
`Back Arc Strip Sweep.cmd` tests the existing positive-volume rule, whole
site funding with both lake settings and a separate donor reserve with exact
storage. Run `probes SWEEP_DIR` for the additional checks.
`outputs/planet-calibration/precheck-p198-strips/` contains the full and
paired histories (`whole.py`, `frozen.py`, `reserve.py`), `account.py` for
the credit and area checks, `warning.py` for a 30 Ma spike and `retirement.py`
and `close.py` for the 3 Ma transfer. `close.py full` checks the corrected
Earth pair against both the earlier runs and an independent restart.
`stage_budget.py` verifies all 240 prescribed steps against pre-transfer
inventories. `Branch Preview.cmd build` uses the selected reserve reference.

Pass 199 (13 Dec, [journal 260](planet-layer/journal/260_2026-12-13_pass-199.md)).
`outputs/planet-calibration/precheck-p199-recipient/capacity.py` applies
an area constraint on the destination graph. Use `examples.py`, then
`events.py ROOT complete selected` and `footprint.py ROOT complete` for the
retirement diagnostics, including the extra hidden layer.

Pass 200 (13 Dec, [journal 261](planet-layer/journal/261_2026-12-13_pass-200.md)).
`outputs/planet-calibration/precheck-p200-hidden/layers.py` combines the donor and
receiver connections and accounts for a second buried layer. `verify.py` tests
controlled examples. `paired.py ROOT complete selected` checks each change
alone and in combination. `storage.py` reconstructs the small contributions.

Pass 201 (13 Dec, [journal 262](planet-layer/journal/262_2026-12-13_pass-201.md)).
`outputs/planet-calibration/precheck-p201-rounding/` tests single-rounding
error (`rounded.py`) and time windows (`limits.py`). Use `full.py` on
the historical control and experimental replay, then `assess.py ROOT --build`
for a separate, labelled `comparison-rounded` atlas and peak chart.

Pass 202 (13 Dec, [journal 263](planet-layer/journal/263_2026-12-13_pass-202.md)).
`outputs/planet-calibration/precheck-p202-free-merge/` contains the
paired free Earth example (`paired.py`), `incidence.py` for the
frozen development mergers, `continue_merge.py` to test the
40 Myr trajectories and `timing.py` to count exposures over 250 Myr.

Pass 203 (13 Dec, [journal 264](planet-layer/journal/264_2026-12-13_pass-203.md)).
`tools/max_elevation.py` reads the highest finished elevation in
`stats.json` at each step and checks the shared snapshots. See
`outputs/planet-calibration/precheck-p203-peaks/difference.py` for the
sampling comparison and `replay.py` for the verified control replay.

Pass 204 (13 Dec, [journal 265](planet-layer/journal/265_2026-12-13_pass-204.md)).
`outputs/planet-calibration/precheck-p204-collision-return/` checks collision
placement (`placement.py`, `audit.py`, `extremes.py`). `maps.py` builds equal-area
images from the saved worlds, `lowlands.py` highlights their largest contiguous
plains, `map_pages.py` and `viewer.py` make the offline comparison, and
`warning_map.py` shows the rejected 30 Ma event. `geotiff.py` exports and
checks the 0 Ma prescribed elevations on the atlas sampling grid. The local
entry point is `outputs/planet-progress-204/index.html`.

Pass 206 (13 Dec, [journal 267](planet-layer/journal/267_2026-12-13_pass-206.md)).
`Mantle Timing Sweep.cmd` compares the original and constant-speed
residual interpolations. Run with `probes SWEEP_DIR` afterwards.
In `outputs/planet-calibration/precheck-p206-clock/`, run `timing.py control`
and `timing.py arc` from the project root with `PYTHONPATH=.` and two Numba
threads. These use the pass 198 development cache and the pass 205
40 Ma prescribed checkpoint. `report.py` reads scalar summaries in
`outputs/mantle-timing-206/`. No per-step rasters are written.

Pass 207 (14 Dec, [regional timeline](planet-layer/prescribed-earth-diagnoses.md),
[journal 268](planet-layer/journal/268_2026-12-14_pass-207.md),
[next steps](planet-layer/follow-up-207.md)). The control is
`outputs/earth-start-206-arc/forced`. Use `scripts.earth_windows` for
verified restarts, `earth_window_read` for material paths and
`earth_window_belt` for Indian profiles. `earth_window_branch` runs paired
replays and `earth_window_floor` records elevations. `python -m scripts.earth_window_view`
builds the [local viewer](../outputs/earth-windows-207/index.html) and
matching CSV from completed files. The experiment scripts live in
`outputs/planet-calibration/precheck-p207-windows/`. See journal 268 for
the command order. `Collision Material Sweep.cmd` tests the optional
thermal timing change. Its `precheck` mode ran on 1058, separately from
the pending development sweep.

The [mantle study](planet-layer/journal/269_2026-12-14_mantle-process.md)
uses `outputs/planet-calibration/precheck-p207-mantle/`. The input,
initialization and accounting tables are in `outputs/earth-mantle-207/`.
Both probe directories expect the project root on `PYTHONPATH` and
two Numba threads. Large outputs are local.

Pass 216 adds the [moving-site and flooding comparison](planet-layer/journal/278_2026-12-15_pass-216.md#reproduction)
under `outputs/planet-calibration/precheck-p216-tracks/`. Replay the pass 215 archive,
reconstruct points, then generate `outputs/earth-tracks-216/index.html` and its CSV tables.
The Earth sea curves are diagnostic inputs only.

[Pass 217](planet-layer/journal/279_2026-12-15_pass-217.md#reproduction)
uses `outputs/planet-calibration/precheck-p217-welds/` with the pass 216 cache to
recover paths through mergers. See `outputs/earth-tracks-217/index.html` for
previous and recovered points and `coverage.csv` for agreement with Müller.

[Pass 218](planet-layer/journal/280_2026-12-15_pass-218.md) updates the same
viewer using `precheck-p216-tracks/pairs.py`. Select Müller for motion or
PALEOMAP for relief. `point-pairs.csv` contains distances for the displayed pairs.

[Pass 219](planet-layer/journal/281_2026-12-15_pass-219.md#reproduction) uses `outputs/planet-calibration/precheck-p219-sources/` and the revised Cao 2017 archive. Open `outputs/earth-sources-219/index.html` for original or transferred site positions. See `motion.csv`, `excluded.csv`, `matched.csv` and `intervals.csv` for the coverage audit, date samples and maximum sea extent.

[Pass 220](planet-layer/journal/282_2026-12-15_pass-220.md#reproduction) checks the extracted `data/PANALESIS` rasters with `outputs/planet-calibration/precheck-p220-panalesis/`. Open `outputs/earth-panalesis-220/index.html` for the repeated heights and modern lowland comparison.

[Pass 221](planet-layer/journal/283_2026-12-15_pass-221.md#reproduction) uses `outputs/planet-calibration/precheck-p221-divergence/`. Open `outputs/earth-divergence-221/index.html` for the original 491 outliers, controls and 40 Ma trials. Read `three-way.csv` for matched means, `totals.csv` for coverage and `outcomes.csv` for losses.

[Pass 222](planet-layer/journal/284_2026-12-15_pass-222.md#reproduction) uses `outputs/planet-calibration/precheck-p222-carriers/`. Open `outputs/earth-carriers-222/index.html` to inspect the 40 and 85 Ma replays. Use `stops.csv` for lost histories, `window.csv` for transfer failures, `motion.csv` for matched coverage and `lowlands.csv` for modern flooding.

[Pass 224](planet-layer/journal/286_2026-12-15_pass-224.md#checks-and-reproduction) uses `outputs/planet-calibration/precheck-p224-lowering/`. Open `outputs/earth-lowering-224/index.html` for the lowland height timeline. See `selected.csv`, `sources.csv`, `controls.csv` and `examples.csv` for events, contributing loads, surface solves and local jumps.

[Pass 225](planet-layer/journal/287_2026-12-15_pass-225.md#reproduction) uses `outputs/planet-calibration/precheck-p225-earth/compare225.py` and `viewer.html` to compare Earth with the pass 224 lowlands. Open `outputs/earth-observed-225/index.html` for the timeline. `events.csv` includes exact simulated events and global sea changes, `maps.csv` and `pairs.csv` use coeval one-degree maps, and `intervals.csv` uses Cao shorelines.

[Pass 226](planet-layer/journal/288_2026-12-15_pass-226.md#method-and-limits) uses `outputs/planet-calibration/precheck-p226-displacement/vertical226.py` and `viewer.html` to compare signed vertical motion. Open `outputs/earth-vertical-226/index.html`, `movement.csv` or `contrasts.csv` for matched date pairs and regional differences.

[Pass 227](planet-layer/journal/289_2026-12-15_pass-227.md#verification-and-reproduction) uses `outputs/planet-calibration/precheck-p227-mechanism/`. Open `outputs/earth-mechanism-227/index.html` for the paired ground histories. `contributions.csv`, `source.csv`, `inheritance.csv`, `pairing.csv` and `jumps.csv` cover surface controls, mantle stress, later supply, material matching and local steps.

[Pass 228](planet-layer/journal/290_2026-12-15_pass-228.md#reproduction) runs both mantle water rules through prescribed Earth from 250 Ma to the present. Code is in `outputs/planet-calibration/precheck-p228-history/`. Open `outputs/earth-history-228/index.html` for the map timeline. Use `intervals.csv`, `heights.csv`, `sensitivity.csv`, `jumps.csv` and `checks.csv` for the paired results. The `lagged` and `continuous` folders contain their own 85 and 42 Ma checkpoints. Use `verify228.resume` to restore them.

[Pass 229](planet-layer/journal/291_2026-12-15_pass-229.md#reproduction) extends the pass 228 tracks to central North America. Use `outputs/planet-calibration/precheck-p229-lowlands/` to regenerate `outputs/earth-lowlands-229/index.html`, `selected.csv`, `budget.csv`, `sources.csv` and `hotspot.csv`.

[Pass 230](planet-layer/journal/292_2026-12-15_pass-230.md#reproduction) adds the optional 660 km transition response and compares it with the open interface using prescribed Earth. Analysis scripts live in `outputs/planet-calibration/precheck-p230-sinking/`. Open `outputs/earth-sinking-230/index.html` for the paired maps and ground histories. Use `restart230.restore` with `partial` and age 85 or 42 to rebuild this experiment.

For Earth timeline maps, use the pass 206 equal-area Mollweide view with the ten discrete `scripts.earth_history.COLORS` bands and unsmoothed 1° cells (user preference, 16 Dec). The [pass 230 viewer](../outputs/planet-calibration/precheck-p230-sinking/viewer.html) samples a cell for each display pixel. Its hover lookup and tracked-site markers use the same projection. Regenerate from saved results with `report230.py`.

[Pass 241](planet-layer/journal/303_2026-12-16_pass-241.md#reproduction) uses `outputs/planet-calibration/precheck-p241-divergence/` to trace ocean-floor supply and test two Pacific polarity choices. Open `outputs/earth-divergence-241/comparison.png` for the trench and lowland comparisons. Use `earth-contacts.csv` for the local Müller trench, speed, age and rigid labels, `effects.csv` for the paired interventions and `earth-lowlands.csv` for the PALEOMAP checks.
