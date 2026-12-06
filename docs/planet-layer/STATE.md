# Planet layer: current state

**As of 5 Dec 2026, after pass 153 (journal 211; the ocean review is journal 206, the Codex review 192).** Rewrite this file at the end of every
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

- **Nothing is running.** Focus stays on the plate stage (user, 27 Nov). References: pass 149's runs (CLAUDE.md).
- **Pass 149 (207): `rift_table` 'first' adopted** (the split rule's Earth target had counted margins twice):
  continental splits ×0.68 / ×0.55, plates ≥ 1 Mkm² near Earth's 20; no terrain claim (land far from water rose
  more than predicted, toward Earth). The young floor did not fall on 2001–2006.
- **Passes 150–152 (208–210): the young floor follows the network's ridge flux** (rigid plates open what they
  close): 4.1–6.2 against Earth's 3.06 km²/yr. Not average plate speed (NNR RMS 4.6–5.6 against 4.4 cm/yr) but flux
  per unit motion; all of the excess is on ridges between slab-attached plates (share 1.22), half more such ridge,
  half faster plates beside it (pass 151's "class mix" reading corrected in 152). The speed law gives Earth's flux on
  Earth's geometry (the review's frozen test), so both halves are the generated geometry. The review's early fast
  phase is fast plates (6.3 cm/yr) on few ridges.
- **Pass 153 (211): the speed law's length inputs are node counts, not lengths** (nodes × h / 2: 0.54 of Bird's
  trench on Earth's plates; the count varies with raster roughness, 1.32 on Earth's boundaries, 1.57–1.78 on the
  model's). Defect confirmed; a contour fix's Earth check failed as written (0.80, the classifier's typing).
- **Next: pass 154, build `boundary_length` 'contour'** (per plate, the contour length beside its own trench,
  ridge and collision nodes), accepted on synthetic caps and bands (within 5% of the true length), then swept with
  a prediction (L_slab ~+10% in the model, L_ridge and L_coll ~+25%). **Then:** per plate how much trench the model
  carries and where (replay); the classifier's polarity on Earth (29% of its subduction line without a downgoing
  side); the ungrounded birth and death hazards (O2); joint binning; Astra's erosion test (191).
- **Review findings, checklist; tell the user when none is open (CLAUDE.md).** Codex (192): 1 ridges open too much:
  open (147–154). 2 land high, crossings: open (joint binning). 3 done (136). 4 rejected (146). 5b borrow check,
  5c source revision: open (next tooling change). 5a, 5d done. **Ocean review (206):** O1 young floor and the early
  fast phase: open (150–154: ridges between slab plates, longer and faster; the law's length inputs are counts, 153). O2 plate births and deaths ungrounded: open. O3 margin counter: fixed (149: counted once; the rule's table replaced). O4 ownership:
  'coverage''s two faults recorded with it (off); oceanic crust ledger: open (next tooling change). O5 geography:
  in problems 1 and 3, concentration on the scorecard. O6 provenance: with 5c.
- Sweeps: ~30 min per seed set (two arms, five borrowed). Pre-check seeds used through 1055; next 1056. Last default
  change: pass 149 (`rift_table` 'first'). Data restored 5 Dec (198 §5; ETOPO reference: the bed). Independent
  review: Astra's ocean review, 5 Dec; next due by ~pass 165 or on a stall.

## The model

`PARAMS` in `packages/planet-tectonics/src/planet_tectonics/params.py` are the model (a bare `simulate_plates`
run): n = 217 (46 km), 1 Myr steps, 250 Myr from a supercontinent; values' sources in `docs/planet-parameter-audit.md`.
Since pass 112 the world reads the plate rasters by conservative remapping ('overlap'; thermal age at the nearest plate
node since 115). The return is material-aware and closed per plate; the rift strains by the opened area. Elevation:
thickened crust, its densified root and sediment on a Te 30 km plate; thinned crust, L and the field local. Merges
carry hidden suture crust into the plate above; isolated hidden nodes keep their column (passes 125–126). Surface
processes carry solid volume; each node's surface follows its column (pass 132). Docked arc crust spreads over at
least its own area (pass 139). Continental splits at Earth's rifted margin counted once (pass 149). Old runs: `crust_review.PREDATING`.

## Scorecard against Earth (headline)

Window rows: six development seeds, mean over the saved snapshots −40 … 0 Myr, pass 149's default
(`sweep-20261205-200937/rift_table-first`, `reviews/geography.txt`); in brackets pass 139's default on the same
seeds (the sweep's control). Rows marked ° are 0 Myr six-seed medians from the 27 Nov review, not yet re-read; rows
marked † are pass 132's and not re-read.

| Measure | Model | Earth | |
|---|---|---|---|
| land, % of the globe | 27.6 (27.3) | 28.1 | close (2001–2006: 26.3 (26.5)) |
| low flat interior (four dry rings, centre < 500 m, relief < 300 m), % of land | 7.1 (4.9); marine 8.6 | 14.2; marine 15.7 | **main failure** |
| land below 200 m among land ≥ 300 km from water, % | 7.5 (6.5); marine 13.3 | 19.4; marine 22.5 | **main failure** |
| same, distance from the main water body only, % | 12.6 (12.2) | 22.0 | short |
| land ≥ 300 km from water / from the main water body, % of land | 55.2 / 63.5 (49.9 / 59.1); marine 63.0 | 62.1 / 68.6; marine 66.1 | short |
| land–water crossings per Mkm²; one-cell holes / islands | 30.1; 166 / 219 (32.3; 181 / 238); marine 25.9; 1 / 217 | 19.1; 13 / 29; marine 17.9; 0 / 28 | rough |
| sub-sea basins, 0 Myr (pass 129) † | 209 | 32 | too many |
| shore step (median height jump across a land–water edge) | 205 m (205) | 132 m | steep |
| water 0–200 m deep, % of water | 5.3 (5.4) | 6.8 | close |
| land median above sea, 0 Myr (`three_factor`) | 548 m (576); 2001–2006: 428 (500) | 380 m | **middle high** |
| land p99, m ° ; top 1% of the surface on the datum, 0 Myr (`hyps`) † | 3,066 ° ; 2,458 m | 4,680 ; 2,461 m | top short ° |
| land above 4 km, % of land; largest connected area above 4 km ° | 0.15; 0.08 Mkm² | 1.90; 2.10 Mkm² | no plateaus |
| median height of continent at 60–65 km total crust, 1° cells ° | 2,855 m | 4,023 m | thick crust stands low |
| crust ≥ 30 km below the datum, share (diagnostic, window; pass 115) † | 0.219 | 0.112 | low tail |
| continental crust area / median thickness ° | 39.5% / 37.3 km | 38.4% / 37.0 km | good |
| ocean floor production (plate pieces T4, −100 … 0 Myr) ; floor < 10 Myr at 0 Myr, median | 5.25 (5.29) km²/yr; 45.4 (49.8) Mkm²; 2001–2006 48.0 (46.5) | 3.37; 29.9 | renews too fast |
| ridge opening (Codex measure, window, pass 147, pass 139's default); ridge length | 4.4–6.8 km²/yr; 77–118k km | 2.93; 70k | not re-read |
| plates ≥ 1 Mkm² at 0 Myr, median; rifted margin counted once, × Earth's per Mkm² (whole run) | 22.5 (31.5); 0.95 (1.28) | 20; 1 | close |
| land concentration, 0 Myr (length of the area-weighted mean unit vector of land; ocean review) | 0.475 (0.480), median | 0.388 | too gathered |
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
4. **The ocean basin.** Ridges open 1.5–2.3× Earth's (147, 206), by length and speed on the generated geometry. The
   plate count is near Earth's since 149 (the split target counted margins twice), but the young floor stays ~1.6×
   Earth's on 2001–2006: the early fast phase and the opening speeds are next.
   Floor over 180 Myr too; transforms reset 2.2–2.9 Mkm² (140); the deep floor too smooth within age.
5. **Long runs** (116, journal 162): crust −3% at 250 Myr, −21% at 1 Gyr (arcs add a third of Earth's ~3 km³/yr);
   plates multiply (8 → 112 in 1 Gyr); nothing gathers continents. 2.7 Gyr needs a secular model.
6. Parked: dynamic topography's placement; the passive edge (0.56× Earth's); plate pieces' T2–T4 FAIL (scored).

## Later stages (recorded, not worked on now; journal 151 §6, `planet-ideal-flow.md` S4 / S7)

- **Landscape:** the largest loss in the finished terrain (seed 1001: 4,448 m forcing alone, 638 m finished); test the
  incision law on Earth first; its handoff lacks a thermal term (Codex 5a). **Secular model:** deferred (28 Nov). **Meso:** to be redone (5d); its procedural statistics are lost (gotchas). **Ice:** with climate, against
  ETOPO's surface. **Other land fractions** (user idea, 4 Dec; option, off): start `cont_fraction` at the target and
  take `water_volume_km3` from the start's level; water alone cannot pass ~40% land. Queued 22 Nov corrections: `gotchas.md`.

## Where things are

| What | Where |
|---|---|
| working rules | `CLAUDE.md` (repo root) |
| decisions (one row each), the journal (one file per pass), traps | `decisions.md` and archives, `journal/`, `gotchas.md` |
| code, scripts, data, commands | `docs/project-map.md` |
| independent reviews: the procedure and new reviews (local only) | `reviews/` (`README.md`, `TEMPLATE.md`, `YYYY-MM-DD-reviewer/`); earlier ones in `docs/review/`, `outputs/review-astra/` |
| probes of each pass | `outputs/planet-calibration/precheck-pNNN-*/` (the pass's journal names its folder) |
| sweeps and their reviews | `outputs/planet-calibration/sweep-*/`, `reviews/` inside; one root `.cmd` each |
