# Planet layer: current state

**As of 7 Dec 2026, after pass 157 (journal 217; the adoption is 216; Astra's broad review is 213, the ocean review 206, Codex 192).** Rewrite this file at the end of every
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
- **Passes 150–154:** the young floor follows the ridge flux (4–6 against 3.06 km²/yr) on ridges between slab plates;
  contour lengths adopted (154), no change beyond drift. **Astra (213):** interiors high at a given crust (A1); roots
  scarce, pressure density lowers the high tail (A2); node-scale relief and the shore jump (A3); opening fast (A4).
- **Passes 155–156, adopted 7 Dec (214–216): the conservative merge weld and the continuous shore loading.** The
  default weld made and lost crust per merge (−3.5%, +6.3% of a small plate's crust); with it fixed (`merge_weld`
  'shares'), `thermal_water_rule` 'below' passes every veto on both sets. Adopted on the user's reading of the event-term
  clause one-sided (it failed two-sided only because hole refills made less crust). Holes 145 → 109, shore step
  213 → 152 m, shallow water 5.2 → 6.4%. Suture stacking (30–60 km hidden crust onto 57–64 km) stays open (with A2).
- **Pass 157 (217), A1:** far land's missing lowlands are height at matched crust, not the crust mix (−9.7 / −0.2
  points). In 35–45 km bins the model's dynamic topography holds interiors up (+265 / +148 m), then Earth's −332 m
  under 40–45 km interiors that the column law lacks. Frozen, removing the dynamic topography halves the lowland
  share (its lows make the lowlands): its placement under continents is the problem, not its mean.
- **Next: pass 158, dynamic topography under continents against Holdt et al. 2022** (by distance from water and from
  slabs, by crust bin; what in the flow puts interiors over positive support), rule first with the frozen check in it.
  **Then:** (159) Earth's thick-interior rest (crust density by thickness, flexure); A2's density law and suture
  stacking; A4's matched ridges.
- **Review findings, checklist; tell the user when none is open (CLAUDE.md).** Codex (192): 1 ridges open too much:
  open (with A4). 2 land high, crossings: open (with A1, A3). 3 done (136). 4 rejected (146). 5b borrow check, 5c
  source revision: open (next tooling change). 5a, 5d done. **Ocean (206):** O1 young floor: open (with A4). O2 plate
  births and deaths ungrounded: open. O3 fixed (149). O4 ownership: 'coverage' off; oceanic crust ledger: open
  (tooling). O5 geography: with A1–A3. O6 provenance: with 5c. **Astra (213):** A1 interiors high: open (157 split it; 158). A2
  plateaus: open (158). A3 shore: done ('below' adopted, 216); crossings: open (with A1). A4 opening speed: open. A5 concentration: answered
  (Earth 0.436 masked). A6 continental area ledger residual, A7 save the loading sea level,
  A8 provenance and exporter units: open (next tooling change).
- Sweeps: ~30 min per seed set (two arms, five borrowed). Pre-check seeds used through 1055; next 1056. Last default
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
| land p99, m ° ; top 1% of the surface on the datum, 0 Myr (`hyps`) † | 3,066 ° ; 2,458 m | 4,680 ; 2,461 m | top short ° |
| land above 4 km, % of land; largest connected area above 4 km ° | 0.15; 0.08 Mkm² | 1.90; 2.10 Mkm² | no plateaus |
| median height of continent at 60–65 km total crust, 1° cells ° | 2,855 m | 4,023 m | thick crust stands low |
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
3. **Plateaus: thick crust stands low and the thickest roots are missing.** More 60–65 km crust than Earth, 1.2 km
   lower; no 70–80 km cells (Earth 0.81 Mkm²). Pick the broadest sustained collision; book flux, root growth,
   spreading, foundering and the 'pressure' density; the lithosphere product matters as much (123).
4. **The ocean basin.** Ridges open 1.5–1.9× Earth's (147, 206), by length and speed on the generated geometry,
   not the speed law's input scale (154). Floor over 180 Myr too; transforms reset 2.2–2.9 Mkm² (140); the deep
   floor too smooth within age.
5. **Long runs** (116, journal 162): crust −3% at 250 Myr, −21% at 1 Gyr (arcs add a third of Earth's ~3 km³/yr);
   plates multiply (8 → 112 in 1 Gyr); nothing gathers continents. 2.7 Gyr needs a secular model.
6. Parked: (dynamic topography's placement: now pass 158); the passive edge (0.56× Earth's); plate pieces' T2–T4 FAIL (scored).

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
