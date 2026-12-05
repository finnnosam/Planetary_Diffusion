# Planet layer: current state

**As of 4 Dec 2026, after pass 139 (journal 196; the Codex review is journal 192).** Rewrite this file at the end of every
pass so it is true; keep it under ~120 lines. The full STATE as it stood after pass 110 is in
`archive/STATE-2026-11-26-pass110.md`; the traps are in `gotchas.md`.

## Target

What the map shows against Earth on the same grid, relative to sea level: how much land, where it is (inland
lowlands, dry interiors, coastline roughness), how high it is (height distribution, mountains, plateaus). The
continents' level on the datum is a diagnostic, not the target: when the two disagree, the target decides and the
datum regression becomes the next problem (user, 26 Nov; journal 149; confirmed by the user 27 Nov, journal 152).
The geography review reports every measure twice: raw, and the marine-water reading (inland depressions spilling
above sea level read at their spill level, on Earth and the planet alike; user, 28 Nov, journal 170). Past results
keep their raw definition; both readings are recomputed when an earlier decision is revisited.

## Right now

- **Nothing is running.** Focus stays on the plate stage (user, 27 Nov).
- **Recent:** 'column' adopted (132); local Airy off (134–135); Codex review (192); the sea-level read fixed (136);
  'below' (137, off); the single-node spike traced to docked arc crust (138, 'owner' off).
- **Pass 139 (196): `dock_spread` 'area' adopted (defect fix).** Docked arc crust spreads over a band no smaller than
  the area it docked with; a trench node short of band walks over its plate (across plates for a one-node speck)
  taking in other trench nodes. Largest one-node docking gain 77 / 116 km → 12 / 11 km, no node-step over 20 km;
  every veto on both sets (Dock Area Sweep, `sweep-20261204-190046` / `-202654`). Geography flat on 1001–1006; on
  2001–2006 a one-sd lean away from Earth (dry interiors −6.0, crossings +3.3): watch it. **New references: arm B**
  (CLAUDE.md). 'below' on it (C) fails V3 on seed 1001's last 40 Myr by 0.009 of crystalline erosion; off.
- **Next: pass 140, the two-plate transform fixtures on the remap** (Codex 4): gross created and consumed area and age
  resets across a transform, on fixtures, before any sweep.
- **Then:** 141 the opening budget by plate pair (length law against torque law; against Bird); the flexural switches
  (`c_dry`, `above`) made continuous; 'below' re-read with the update share's spread over more than one control set
  (it cuts holes ~75 and the shore step 40–60 m on every set); the joint binning of continental columns against
  CRUST1.0 / ETOPO and Astra's erosion test (journal 191). Queued with the next tooling change: source revision in
  run files; borrow check requires every field, time, sidecar.
- **Codex review findings (192), checklist; tell the user when none is open (CLAUDE.md):** 1 ridges open too much:
  open (141). 2 land high, crossings: open (joint binning). 3 sea-level read: done (136). 4 transform crust: open
  (140). 5b borrow check, 5c source revision: open (next tooling change). 5a, 5d: later stages (192 §2.6), done.
- Sweep time: two arms borrowing five controls 26–31 min; three arms run fresh ~85–90 min per seed set. Next
  pre-check seed 1038. Last default change: pass 139. Independent review last 3 Dec (Codex); next due by ~pass 150.

## The model

`PARAMS` in `packages/planet-tectonics/src/planet_tectonics/params.py` are the model (a bare `simulate_plates`
run): n = 217 (46 km), 1 Myr steps, 250 Myr from a supercontinent; values' sources in `docs/planet-parameter-audit.md`.
Since pass 112 the world reads the plate rasters by conservative remapping ('overlap'; thermal age at the nearest plate
node since 115). The return is material-aware and closed per plate; the rift strains by the opened area. Elevation:
thickened crust, its densified root and sediment on a Te 30 km plate; thinned crust, L and the field local. Merges
carry hidden suture crust into the plate above; isolated hidden nodes keep their column (passes 125–126). Surface
processes carry solid volume; each node's surface follows its column (pass 132). Docked arc crust spreads over at
least its own area (pass 139). Old runs: `crust_review.PREDATING`.

## Scorecard against Earth (headline)

Window rows: six development seeds, mean over the saved snapshots −40 … 0 Myr, pass 139's default
(`sweep-20261204-190046/dock_spread-area_thermal_water_rule-whole`, `reviews/geography.txt`); in brackets pass 132's
default on the same seeds. Rows marked ° are 0 Myr six-seed medians from the 27 Nov review, not yet re-read; rows
marked † are pass 132's and not re-read.

| Measure | Model | Earth | |
|---|---|---|---|
| land, % of the globe | 27.3 (27.2) | 28.1 | close (2001–2006: 26.5 (27.0)) |
| low flat interior (four dry rings, centre < 500 m, relief < 300 m), % of land | 4.9 (5.3); marine 6.4 | 14.2; marine 15.7 | **main failure** |
| land below 200 m among land ≥ 300 km from water, % | 6.5 (6.7); marine 13.3 | 19.4; marine 22.5 | **main failure** |
| same, distance from the main water body only, % | 12.2 (12.2) | 22.0 | short |
| land ≥ 300 km from water / from the main water body, % of land | 49.9 / 59.1 (49.4 / 58.0); marine 58.8 | 62.1 / 68.6; marine 66.1 | short |
| land–water crossings per Mkm²; one-cell holes / islands | 32.3; 181 / 238 (32.5; 177 / 238); marine 27.7; 1 / 235 | 19.1; 13 / 29; marine 17.9; 0 / 28 | rough |
| sub-sea basins, 0 Myr (pass 129) † | 209 | 32 | too many |
| shore step (median height jump across a land–water edge) | 205 m (198) | 132 m | steep |
| water 0–200 m deep, % of water | 5.4 (5.6) | 6.8 | close |
| land median above sea, 0 Myr (`three_factor`) | 576 m (535; sd between seeds 145) | 380 m | **middle high** |
| land p99, m ° ; top 1% of the surface on the datum, 0 Myr (`hyps`) † | 3,066 ° ; 2,458 m | 4,680 ; 2,461 m | top short ° |
| land above 4 km, % of land; largest connected area above 4 km ° | 0.15; 0.08 Mkm² | 1.90; 2.10 Mkm² | no plateaus |
| median height of continent at 60–65 km total crust, 1° cells ° | 2,855 m | 4,023 m | thick crust stands low |
| crust ≥ 30 km below the datum, share (diagnostic, window; pass 115) † | 0.219 | 0.112 | low tail |
| continental crust area / median thickness ° | 39.5% / 37.3 km | 38.4% / 37.0 km | good |
| ocean floor production (plate pieces T4, −100 … 0 Myr) ; floor < 10 Myr ° | 5.33 (5.04) km²/yr; 47.4 Mkm² | 3.37; 29.9 | renews too fast |
| deep-floor neighbour difference ° | 39 m | 77 m | too smooth |
| crystalline continent lost, elapsed 250 → 500 Myr (seeds 1001 / 1002) ° | 16.7 / 10.7% | — | late drift |

## Open problems (plate stage), in order

1. **The land's middle stands high and the interiors have lost their lowlands.** The lowest land is thin coastal
   crust from margin rules at Earth's rates (117–121); normal-crust land stands high on the support side. On Earth's
   own columns the flexed law is twice too wide and too steep on ordinary crust (123). Not the cause: the crust–L
   pairing (133). Local Airy raises the median 150–180 m (134, off). Belt erosion is wrong in shape by height (135,
   191). Codex (192): 84% of the excess crossings lie between two continental nodes; next, the joint binning.
2. **Rough coastlines and missing inland lowlands.** The gaps stay large. The 209 sub-sea basins (Earth 32) are not
   the conversion's work; flexure carries the node-scale coast (107). The thermal term's water loading jumps 0.45 |dl|
   at the shore (136); 'below' (off) cuts the shore step 40–60 m and holes by ~75 on every set (137–139), not islands
   or crossings. Lone one-node continental specks, mostly sub-sea, are the island excess's material (138): a lead.
3. **Plateaus: thick crust stands low and the thickest roots are missing.** More 60–65 km crust than Earth, standing
   1.2 km lower; no 70–80 km cells (Earth 0.81 Mkm²). Pick the broadest sustained collision by incoming volume and
   duration; book flux, root growth, spreading, foundering and the 'pressure' density. The shortfall depends on the
   lithosphere product as much as on densification (123). Not a Tibet per seed.
4. **The ocean basin.** Ridges open too much: 3.92 against 2.93 km²/yr on seed 1001 (length +12%, full rate +19%;
   journal 192). Too much floor under 10 Myr and over 180 Myr. Pass 141 splits the opening by plate pair and motion
   law. The deep floor is too smooth within age. All ocean–ocean convergence is trench.
5. **Long runs** (116, journal 162): crust −3% at 250 Myr, −21% at 1 Gyr (arcs add a third of Earth's ~3 km³/yr);
   plates multiply (8 → 112 in 1 Gyr); nothing gathers continents. 2.7 Gyr needs a secular model.
6. Parked: the dynamic topography's placement; the passive edge (0.56× Earth's length) and the breakup lottery; the
   plate pieces' T2 / T3 / T4 marked FAIL (scored).

## Later stages (recorded, not worked on now; journal 151 §6, `planet-ideal-flow.md` S4 / S7)

- **Landscape: the largest loss in the finished terrain** (seed 1001: 4,448 m with forcing alone, 638 m finished);
  first test the incision law on Earth, then replay the belts at parcel-time erodibility. Its handoff lacks a thermal
  term (Codex 5a). **Secular model** for 2.7 Gyr runs: deferred (user, 28 Nov). **Meso:** to be redone (5d).
- **Other land fractions** (user idea, 4 Dec; mainline stays Earth): start `cont_fraction` (0.38, a `PlateSim`
  argument) at the target and set `water_volume_km3` from the start's own level at that land share (option, off).
  Water alone cannot pass ~40% land (it exposes floor). Earth-numbered checks become diagnostics; tectonics untested.

Corrections queued from the 22 Nov review: `gotchas.md`, last section.

## Where things are

| What | Where |
|---|---|
| working rules | `CLAUDE.md` (repo root) |
| decisions (one row each), the journal (one file per pass), traps | `decisions.md` and archives, `journal/`, `gotchas.md` |
| code, scripts, data, commands | `docs/project-map.md` |
| independent reviews: the procedure and new reviews (local only) | `reviews/` (`README.md`, `TEMPLATE.md`, `YYYY-MM-DD-reviewer/`); earlier ones in `docs/review/`, `outputs/review-astra/` |
| probes of each pass | `outputs/planet-calibration/precheck-pNNN-*/` (the pass's journal names its folder) |
| sweeps and their reviews | `outputs/planet-calibration/sweep-*/`, `reviews/` inside; one root `.cmd` each |
