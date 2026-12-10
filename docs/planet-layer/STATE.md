# Planet layer: current state

**As of 9 Dec 2026, after pass 163 (journal 224; the GPT-6 tectonics review is 222; the adoption is 216; Astra's broad review is 213, the ocean review 206, Codex 192).** Rewrite this file at the end of every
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
- **Passes 157–163 (217–224):** A1, far land's lowlands are missing by height at matched crust (remainder: pass 123's
  "half Airy"). A2, three passes without an adoption: 161 density law and foundering depth; 162 belt budget (the
  steady-geotherm crust flow removes 0.98 of the excess above 65 km within ~1 Myr; erosion trims only the surface
  above ~3 km); 163 Flow Geotherm Sweep (`sweep-20261209-205311` / `-214758`): `flow_geotherm` 'transient' built, not
  adopted. It passes every veto; crust ≥ 65 km ×3.06 / ×1.30, ≥ 70 km 0.044 / 0.015 Mkm² (prediction fails on both
  sets); land above 4 km +0.27 / +0.17 points; land median −35 / −15 m. With 'uniform' it makes towers (veto fails).
  **A2 is set aside**; leads: the belt budget replayed on 'transient' runs; 'transient' with the 72.04 km foundering.
- **Next: pass 164, A1 / G3, evidence checkpoint** (rule first): the interior basin sediment budget. Sediment cover by
  crust bin with its sources and sinks; whether thick interiors ever hold a basin; how long basin floors stay just
  above sea level; the largest connected 0–200 m lowland and the inland-lowland share. **Then:** A4's matched ridges.
  **Progress check:** 157–163 have not moved the target and 162–164 adopt nothing, so **the independent review falls
  due when pass 164 ends**: tell the user then (`reviews/README.md`).
- **Review findings, checklist; tell the user when none is open (CLAUDE.md).** Codex (192): 1 ridges open too much:
  open (with A4). 2 land high, crossings: open (with A1, A3). 3 done (136). 4 rejected (146). 5b borrow check, 5c
  source revision: open (next tooling change). 5a, 5d done. **Ocean (206):** O1 young floor: open (with A4). O2 plate
  births and deaths ungrounded: open. O3 fixed (149). O4 ownership: 'coverage' off; oceanic crust ledger: open
  (tooling). O5 geography: with A1–A3. O6 provenance: with 5c. **Astra (213):** A1 interiors high: open (157 split it; 158–160: not the field's placement, not L; remainder 'half Airy'). A2
  plateaus: open, set aside (161 density law, foundering depth; 162 crust flow removes the roots; 163 transient geotherm: none adopted). A3 shore: done ('below' adopted, 216); crossings: open (with A1). A4 opening speed: open. A5 concentration: answered
  (Earth 0.436 masked). A6 continental area ledger residual, A7 save the loading sea level,
  A8 provenance and exporter units: open (next tooling change). **GPT-6 (222):** G1 root buoyancy: open (163: cold roots kept, not enough; set aside with A2).
  G2 belt budget: answered (162: flow removes the roots, erosion trims the high surface). G3 connected lowlands, interior sediment: open (pass 164).
  G4 dynamic topography: answered (kept; random part an assumption, audit; remainder test, gotchas). G5 provenance:
  with A8. G6 history: noted.
- Sweeps: ~30 min per seed set (two arms, five borrowed), ~1:20 for four arms. Pre-check seeds used through 1056;
  next 1057. Last default change: 7 Dec (`merge_weld` 'shares', `thermal_water_rule` 'below'; 216). Reviews: Astra's
  ocean (206) and broad (213), GPT-6's tectonics (222). Suture stacking stays open (with A2).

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
| low flat interior (four dry rings, centre < 500 m, relief < 300 m), % of land | 8.7 (8.3); marine 11.1 | 14.2; marine 15.7 | **main failure** (164) |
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
| continental crust area / median thickness ° | 39.5% / 37.3 km | 38.4% / 37.0 km | good |
| ocean floor production (plate pieces T4, −100 … 0 Myr) ; floor < 10 Myr at 0 Myr, median | 4.94 (5.17) km²/yr; floor < 10 Myr 47.5 (pass 154, not re-read) | 3.37; 29.9 | renews too fast |
| ridge flux (`flux.py`, window, development seeds); ridge length | 4.8–5.8 (4.1–6.2) km²/yr; 72–98k km | 3.06; 80k | too much |
| plates ≥ 1 Mkm² at 0 Myr, median; rifted margin counted once, × Earth's per Mkm² (whole run) | 26.5 (22.5); 0.80 (0.95) | 20; 1 | close |
| land concentration, 0 Myr (length of the area-weighted mean unit vector of land; ice regions out) | 0.482 (0.475), median | 0.436 | not a gap (A5) |
| deep-floor neighbour difference ° | 39 m | 77 m | too smooth |

## Open problems (plate stage), in order

1. **The land's middle stands high and the interiors have lost their lowlands.** Normal-crust land stands high, thin
   coastal crust low (117–121); the flexed law is too wide and steep on Earth's columns (123). Lowlands lack connected
   extent (5.3 against 10.8 Mkm²) and inland reach; thick interiors are bare (43 m of cover on 40–45 km crust against
   ~500 m) while 30–35 km crust sits 20 m above sea (222, G3): the interior sediment budget is next after 162.
2. **Rough coastlines.** 209 sub-sea basins (Earth 32); 'below' adopted (holes 145 → 109, shore step 213 → 152 m);
   lone specks are the island excess's material (138); sliding boundaries alias (140); 'coverage' off.
3. **Plateaus: thick crust stands low and the thickest roots are missing.** 55–65 km crust 1.0 km below Earth's, in
   the law (161); no crust ≥ 70 km (Earth 0.70 Mkm²). The steady-geotherm crust flow removes the excess above 65 km
   within ~1 Myr (162); a transient geotherm keeps some cold roots but far from Earth's (163). Set aside after 161–163;
   next caps to book: foundering at 65 km and erosion above ~3 km.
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
