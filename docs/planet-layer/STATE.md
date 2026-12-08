# Planet layer: current state

**As of 7 Dec 2026, after pass 161 (journal 221; the adoption is 216; Astra's broad review is 213, the ocean review 206, Codex 192).** Rewrite this file at the end of every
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

- **Nothing is running.** Focus stays on the plate stage (user, 27 Nov). References: the Merge Weld Sweep's adopted arms (CLAUDE.md).
- **Adopted 7 Dec (214–216):** `merge_weld` 'shares' and `thermal_water_rule` 'below' (holes 145 → 109, shore step
  213 → 152 m). Suture stacking (30–60 km hidden crust onto 57–64 km) stays open (with A2).
- **Passes 157–160 (217–220), A1:** far land's missing lowlands are height at matched crust, not the crust mix; not
  the dynamic field's placement (selection), not the lithosphere (model C −13 m against Earth's, median product).
  A1's remainder is pass 123's "added crust stands about half Airy height".
- **Pass 161 (221), A2:** Earth's 55–65 km crust stands 1.2 km above the model's law (1.5× its equilibrium
  densification; near uniform-density Airy). Deep Root Sweep (`sweep-20261207-154329` / `-170126`): 'uniform' ×
  foundering at 72.04 km (the law's neutral depth), crossed. **Nothing adopted**: no arm met its prediction on both
  sets. 'uniform' lifts the high tail (land > 4 km 0.12 → 0.23 / 0.54%, p99 +190 / +686 m) but less than frozen
  columns promise; 72 km makes no 70 km crust: flow and erosion cap thickening first. Both options stay off.
- **Next: pass 162, A2, evidence checkpoint** (rule first): the volume budget of crust ≥ 55 km by term (collision
  supply, the crust flow, erosion, foundering), last 40 Myr, on the default and on arm D. The term that holds columns
  below 65–70 km is the next arm. **Progress check:** 157–161 have not moved the target; if 162 ends without a swept
  arm, the independent review falls due (tell the user). **Then:** A4's matched ridges.
- **Review findings, checklist; tell the user when none is open (CLAUDE.md).** Codex (192): 1 ridges open too much:
  open (with A4). 2 land high, crossings: open (with A1, A3). 3 done (136). 4 rejected (146). 5b borrow check, 5c
  source revision: open (next tooling change). 5a, 5d done. **Ocean (206):** O1 young floor: open (with A4). O2 plate
  births and deaths ungrounded: open. O3 fixed (149). O4 ownership: 'coverage' off; oceanic crust ledger: open
  (tooling). O5 geography: with A1–A3. O6 provenance: with 5c. **Astra (213):** A1 interiors high: open (157 split it; 158–160: not the field's placement, not L; remainder 'half Airy'). A2
  plateaus: open (161 swept the density law and foundering depth, not adopted; 162 the thick crust's budget). A3 shore: done ('below' adopted, 216); crossings: open (with A1). A4 opening speed: open. A5 concentration: answered
  (Earth 0.436 masked). A6 continental area ledger residual, A7 save the loading sea level,
  A8 provenance and exporter units: open (next tooling change).
- Sweeps: ~30 min per seed set (two arms, five borrowed). Pre-check seeds used through 1055; next 1056. Sweeps of four arms: ~1:20 per seed set. Last default
  change: 7 Dec (`merge_weld` 'shares', `thermal_water_rule` 'below'). Data restored 5 Dec (198 §5). Independent review: Astra's ocean
  review, 5 Dec; Astra's broad review, 6 Dec (213); next due by ~pass 170 or on a stall.

## The model

`PARAMS` in `packages/planet-tectonics/src/planet_tectonics/params.py` are the model (a bare `simulate_plates`
run): n = 217 (46 km), 1 Myr steps, 250 Myr from a supercontinent; values' sources in `docs/planet-parameter-audit.md`.
Since pass 112 the world reads the plate rasters by conservative remapping ('overlap'; thermal age at the nearest plate
node since 115). The return is material-aware and closed per plate; the rift strains by the opened area. Elevation:
thickened crust, its densified root and sediment on a Te 30 km plate; thinned crust, L and the field local. Merges
carry hidden suture crust into the plate above; isolated hidden nodes keep their column (passes 125–126). Surface
processes carry solid volume; each node's surface follows its column (pass 132). Docked arc crust spreads over at
least its own area (pass 139). Continental splits at Earth's rifted margin counted once (pass 149). The speed law reads boundary lengths as contours (pass 154).
Merges move the small plate's crust whole; the thermal term is water-loaded only below the sea (pass 156). Old runs: `crust_review.PREDATING`.

## Scorecard against Earth (headline)

Window rows: six development seeds, mean over the saved snapshots −40 … 0 Myr, today's default
(`sweep-20261207-121816/merge_weld-shares_thermal_water_rule-below`, `reviews/geography.txt`); in brackets pass 154's
default on the same seeds (the sweep's control). Rows marked ° are 0 Myr six-seed medians from the 27 Nov review, not yet re-read; rows
marked † are pass 132's and not re-read.

| Measure | Model | Earth | |
|---|---|---|---|
| land, % of the globe | 27.7 (27.6) | 28.1 | close (2001–2006: 25.4 (26.1)) |
| low flat interior (four dry rings, centre < 500 m, relief < 300 m), % of land | 8.7 (8.3); marine 11.1 | 14.2; marine 15.7 | **main failure** |
| land below 200 m among land ≥ 300 km from water, % | 8.0 (7.2); marine 15.0 | 19.4; marine 22.5 | **main failure** |
| same, distance from the main water body only, % | 13.5 (12.1) | 22.0 | short |
| land ≥ 300 km from water / from the main water body, % of land | 55.4 / 63.8 (56.7 / 64.4); marine 64.0 | 62.1 / 68.6; marine 66.1 | short |
| land–water crossings per Mkm²; one-cell holes / islands | 28.1; 109 / 244 (28.6; 145 / 216); marine 24.5; 1 / 240 | 19.1; 13 / 29; marine 17.9; 0 / 28 | rough |
| sub-sea basins, 0 Myr (pass 129) † | 209 | 32 | too many |
| shore step (median height jump across a land–water edge) | 152 m (213) | 132 m | close |
| water 0–200 m deep, % of water | 6.4 (5.2) | 6.8 | close |
| land median above sea, 0 Myr (`three_factor`) | 483 m (499); 2001–2006: 452 (473) | 380 m | **middle high** |
| land p99 above sea, window (`hightail`, pass 161); top 1% of the surface on the datum, 0 Myr (`hyps`) † | 2,752 m (2001–2006: 2,771); 2,458 m | 4,680; 2,461 m | top short |
| land above 4 km, % of land; largest connected area above 4 km (window, pass 161) | 0.12; 0.064 Mkm² | 1.90; 2.10 Mkm² | no plateaus |
| crystalline crust 60–65 km, mean height above sea; crust ≥ 65 / ≥ 70 km, Mkm² (0 Myr, pass 161) | 2,724 m; 0.27 / 0 | 3,880 m; 1.64 / 0.70 | thick crust low, no roots |
| crust ≥ 30 km below the datum, share (diagnostic, window; pass 115) † | 0.219 | 0.112 | low tail |
| continental crust area / median thickness ° | 39.5% / 37.3 km | 38.4% / 37.0 km | good |
| ocean floor production (plate pieces T4, −100 … 0 Myr) ; floor < 10 Myr at 0 Myr, median | 4.94 (5.17) km²/yr; floor < 10 Myr 47.5 (pass 154, not re-read) | 3.37; 29.9 | renews too fast |
| ridge flux (`flux.py`, window, development seeds); ridge length | 4.8–5.8 (4.1–6.2) km²/yr; 72–98k km | 3.06; 80k | too much |
| plates ≥ 1 Mkm² at 0 Myr, median; rifted margin counted once, × Earth's per Mkm² (whole run) | 26.5 (22.5); 0.80 (0.95) | 20; 1 | close |
| land concentration, 0 Myr (length of the area-weighted mean unit vector of land; ice regions out) | 0.482 (0.475), median | 0.436 | not a gap (A5) |
| deep-floor neighbour difference ° | 39 m | 77 m | too smooth |

## Open problems (plate stage), in order

1. **The land's middle stands high and the interiors have lost their lowlands.** The lowest land is thin coastal
   crust (margin rules at Earth's rates, 117–121); normal-crust land stands high. On Earth's columns the flexed law is
   twice too wide and too steep (123). Not the crust–L pairing (133); local Airy raises the median (134, off); belt
   erosion is wrong in shape by height (135, 191). Codex: 84% of excess crossings lie between continental nodes.
2. **Rough coastlines and missing inland lowlands.** 209 sub-sea basins (Earth 32), not the conversion's (107). The
   thermal water loading jumps 0.45 |dl| at the shore (136); 'below' cuts the shore step 40–80 m and holes by
   50–75 (137–139, 155, 156; adopted 7 Dec: holes 145 → 109, shore step 213 → 152 m). Lone specks are the island excess's material (138). Sliding boundaries alias (140); 'coverage' off.
3. **Plateaus: thick crust stands low and the thickest roots are missing.** 55–65 km crust 1.0 km below Earth's,
   all in the law (Earth stands near uniform Airy, 161); no crust ≥ 70 km (Earth 0.70 Mkm²). Neither 'uniform' nor
   foundering at 72 km fixes it in a run (161): flow and erosion cap thickening first; their budget is next (162).
4. **The ocean basin.** Ridges open 1.5–1.9× Earth's (147, 206), by length and speed on the generated geometry,
   not the speed law's input scale (154). Floor over 180 Myr too; transforms reset 2.2–2.9 Mkm² (140); the deep
   floor too smooth within age.
5. **Long runs** (116, journal 162): crust −3% at 250 Myr, −21% at 1 Gyr (arcs add a third of Earth's ~3 km³/yr);
   plates multiply (8 → 112 in 1 Gyr); nothing gathers continents. 2.7 Gyr needs a secular model.
6. Parked: the short dynamic field's amplitude under continents (158; Earth does not measure it); the passive edge (0.56× Earth's); plate pieces' T2–T4 FAIL (scored).

## Later stages (recorded, not worked on now; journal 151 §6, `planet-ideal-flow.md` S4 / S7)

- **Landscape:** the largest loss in the finished terrain (seed 1001: 4,448 m forcing alone, 638 m finished); test the
  incision law on Earth first; its handoff lacks a thermal term (Codex 5a). Secular model deferred (28 Nov); meso to
  be redone (5d); ice with climate. **Other land fractions** (user idea, 4 Dec; option, off). Queued: `gotchas.md`.

## Where things are

| What | Where |
|---|---|
| working rules | `CLAUDE.md` (repo root) |
| decisions (one row each), the journal (one file per pass), traps | `decisions.md` and archives, `journal/`, `gotchas.md` |
| code, scripts, data, commands | `docs/project-map.md` |
| independent reviews: the procedure and new reviews (local only) | `reviews/` (`README.md`, `TEMPLATE.md`, `YYYY-MM-DD-reviewer/`); earlier ones in `docs/review/`, `outputs/review-astra/` |
| probes of each pass | `outputs/planet-calibration/precheck-pNNN-*/` (the pass's journal names its folder) |
| sweeps and their reviews | `outputs/planet-calibration/sweep-*/`, `reviews/` inside; one root `.cmd` each |
