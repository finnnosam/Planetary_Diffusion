# Planet layer: current state

**As of 5 Dec 2026, after pass 145 (journal 202; the Codex review is journal 192).** Rewrite this file at the end of every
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

- **Nothing is running.** Focus stays on the plate stage (user, 27 Nov). References: pass 139's runs (CLAUDE.md).
- **Recent:** 'column' adopted (132); sea-level read fixed (136); `dock_spread` 'area' adopted (139; watch its
  confirmation-set lean: dry interiors −6.0, crossings +3.3, about one sd each). Pass 140 (197): nearest-node ownership
  aliases under tangential slip (0.16–0.21 Mkm² of age-zero crust per step on a sliding boundary; Codex 4 confirmed).
- **Passes 141–143 (198–200): `claim_rule` 'coverage' built, off.** Fixtures clean (shear, co-rotation zero; opening
  97–108% after a one-off lag). 141 failed V3 by false subduction (fixed in 142: continent hidden only under
  continent); 142's holes and merges made crust (fixed in 143: refills spread their continental source's column,
  `spread_columns`; the weld moves the small plate's crust whole, `_merge_shares`). Refill Spread Sweep
  (`sweep-20261205-132826` / `-140206`): holes, merges, `cont_subducted` 0 on 12 of 12 seeds, V3 in range on both
  sets, development land +0.007, crossings −1.1 (confirmation +0.016, −2.8); **but the basement veto fails on seed 2006
  (5.8 km³ unbooked thinning of young ocean): not adopted.** Default bit-identical.
- **Passes 144–145 (201–202): the basement veto.** On unused seed 1043 an "unbooked" deficit was booked erosion of normal
  oceanic crust under the sea; it is now booked (`ocean_crust_eroded_submerged_normal_m3`) and the veto counts it (the
  user's decision). 'coverage' re-swept under it (bit-identical to 143): seed 2006 still fails (5.8 km³; its under-sea
  cut is 0.0). Known: a ridge crest stood above sea at −70 Myr, was cut (13.2 km³ booked), and the young ocean's
  deficit later stood at 1.45 times the cut. **Not adopted.**
- **Next: pass 146, new plate nodes over a cut ridge cell** (unused seeds; do they carry more deficit than the cell
  had?). **Then:** 147 the opening budget by plate pair; flexural switches made continuous; 'below' re-read with a
  wider control spread; joint binning against CRUST1.0 / ETOPO; Astra's erosion test (191).
- **Data (5 Dec):** restored after my deletion (198 §5); checksums match; meso's `synthetic_map_stats.json` lost. The
  ETOPO reference is the **bed** elevation, kept (user: ice comes with the climate stage).
- **Codex review findings (192), checklist; tell the user when none is open (CLAUDE.md):** 1 ridges open too much:
  open (147). 2 land high, crossings: open (joint binning). 3 sea-level read: done (136). 4 transform crust: defect
  confirmed (140), 'coverage' built, V3 passes (143), basement open (144–146). 5b borrow
  check, 5c source revision: open (next tooling change). 5a, 5d: later stages (192 §2.6), done.
- Sweep time: two arms borrowing five controls 26–32 min per seed set. Next pre-check seed 1044. Last default change:
  pass 139. Independent review last 3 Dec (Codex); next due by ~pass 150.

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
   crust (margin rules at Earth's rates, 117–121); normal-crust land stands high. On Earth's columns the flexed law is
   twice too wide and too steep (123). Not the crust–L pairing (133); local Airy raises the median (134, off); belt
   erosion is wrong in shape by height (135, 191). Codex: 84% of excess crossings lie between continental nodes.
2. **Rough coastlines and missing inland lowlands.** 209 sub-sea basins (Earth 32), not the conversion's (107). The
   thermal water loading jumps 0.45 |dl| at the shore (136); 'below' (off) cuts the shore step 40–60 m and holes by
   ~75 (137–139). Lone specks are the island excess's material (138). Sliding boundaries alias (140); 'coverage' off.
3. **Plateaus: thick crust stands low and the thickest roots are missing.** More 60–65 km crust than Earth, 1.2 km
   lower; no 70–80 km cells (Earth 0.81 Mkm²). Pick the broadest sustained collision; book flux, root growth,
   spreading, foundering and the 'pressure' density; the lithosphere product matters as much (123).
4. **The ocean basin.** Ridges open too much: 3.92 against 2.93 km²/yr on seed 1001 (length +12%, rate +19%; 192).
   Too much floor under 10 Myr and over 180 Myr; transforms reset 2.2–2.9 Mkm² (140). Pass 147 splits the opening
   by plate pair. The deep floor is too smooth within age.
5. **Long runs** (116, journal 162): crust −3% at 250 Myr, −21% at 1 Gyr (arcs add a third of Earth's ~3 km³/yr);
   plates multiply (8 → 112 in 1 Gyr); nothing gathers continents. 2.7 Gyr needs a secular model.
6. Parked: the dynamic topography's placement; the passive edge (0.56× Earth's length) and the breakup lottery; the
   plate pieces' T2 / T3 / T4 marked FAIL (scored).

## Later stages (recorded, not worked on now; journal 151 §6, `planet-ideal-flow.md` S4 / S7)

- **Landscape:** the largest loss in the finished terrain (seed 1001: 4,448 m forcing alone, 638 m finished); test the
  incision law on Earth first; its handoff lacks a thermal term (Codex 5a). **Secular model:** deferred (28 Nov). **Meso:** to be redone (5d); its procedural statistics are lost (gotchas). **Ice:** with climate, against
  ETOPO's surface. **Other land fractions** (user idea, 4 Dec; option, off): start `cont_fraction` at the target and
  take `water_volume_km3` from the start's level; water alone cannot pass ~40% land.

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
