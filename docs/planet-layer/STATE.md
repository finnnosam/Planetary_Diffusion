# Planet layer: current state

**As of 28 Nov 2026, after pass 121 (journal 167).** Rewrite this file at the end of every pass so it is true; keep it
under ~120 lines. The full STATE as it stood after pass 110 is in `archive/STATE-2026-11-26-pass110.md`; the traps are
in `gotchas.md`.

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
- **Pass 115 adopted `therm_read` 'nearest'** as a defect fix (user, 28 Nov; journals 160–161): Thermal Read Sweep
  `sweep-20261128-125543` / `-134224`, land +1.4 points, shore step −128 / −122 m; far low land −3.8 / −2.4, holes
  +59 / +84; no terrain claim. The basement veto is `precheck-p115-basement/ocean_thin_net.py` (net of booked erosion).
- **Pass 116 (diagnostic, user-asked, journal 162):** the late crust loss is booked erosion outrunning arcs; a 1 Gyr run
  stays clean, keeps 79% of its crystalline continent, plates 8 → 112, no new supercontinent (open problem 5).
- **Passes 117–121 (journals 163–167), evidence checkpoints on the land's high middle:** the lowest land is thin
  coastal crust (81% within 150 km of water, Earth 45%), thinned mostly at active margins by back-arc extension and
  forearc erosion (35% each), rifts 22%. Both margin rules run at Earth's rate per unit of consumed ocean, and the
  back-arc's thin crust matches Earth's (excess 0.175 / 0.185). Normal-crust land's middle stands 166 m high on the
  dynamic field (+97 m where Earth's residual is −128) and thinner L (145 against 163 km): the support side is the lead.
- **Third independent review (journals 168–169):** the assembled column, applied to Earth, predicts land heights 1.5×
  too wide (the cause is not yet separated); the marine-water reading is now in the geography review beside the raw one
  (user's decision, journal 170). Independent Moho data are on the grid (journal 171,
  `outputs/planet-reference/moho-independent-n217.npz`). **Next (pass 122):** Astra's test 1 on ordinary crust (journal 172: lower 48 first, then the AusMoho points
  weighted; low-elevation cells at 1°; bins, then substitution; no densification arm until thick-root data exist) with Astra's test 2 (densification × L cap × four lithosphere products,
  30–45 and 55–80 km apart) and the closed-basin comparison, each static and rule first.
- **Thick-root data, in progress (journal 172's gap):** the user is downloading Rivadeneyra-Vera et al. 2019's South
  America compilation (Zenodo 2604359) into `data/moho/sam_rivadeneyra2019/`: the three `Compilation_SAm*` point files,
  `RivadeneyraVera_etal_JGR2019Mar24.IXYEHU.dat` and `Moho_SAm_Rivadeneyra_etal_JGR_v2019Mar25.grd`. Check them
  against Zenodo's md5s, add them to `planet_earth.manifest`, read their column headers, and add them to
  `moho_on_grid.py`. Tibet: no clean compilation found yet (journal 172).
- Speed: a regular two-arm, six-seed sweep with five borrowed controls takes about 23–25 minutes. Launchers must
  match `sweep-2026*` in `:latest` (gotchas).
- Next unused pre-check seed: 1033. Last default change to the plate layer: pass 115 (`therm_read`). Confirmation seed
  2001 was replayed once for integrity only (pass 115, user's leave); it stays a confirmation seed.
- Independent review: done 28 Nov (`docs/review/2026-11-28-review.md`); next by about pass 136.

## The model

`PARAMS` in `packages/planet-tectonics/src/planet_tectonics/params.py` are the current model: a bare
`simulate_plates` run is it. n = 217 (46 km), 1 Myr steps, 250 Myr from a supercontinent. Where each value comes from:
`docs/planet-parameter-audit.md`. The settings by area and their dates: the archived STATE §3. Since pass 112 the
world grid reads the plate rasters by first-order conservative remapping ('overlap'), except the lithosphere's thermal
age, read at the nearest plate node since pass 115. The return is material-aware: a loss is taken only from material
above each node's floor, gains and losses are closed per plate without a uniform offset, and any shortfall is booked.
The rift strains by the area the plates open. Old runs read with `crust_review.PREDATING` 'nearest' / 'world' / 'remap'.

## Scorecard against Earth (headline)

Window rows: six development seeds, mean over the saved snapshots −40 … 0 Myr, **the new default**
(`sweep-20261128-125543/therm_read-nearest`, `reviews/geography.txt`, `column_pair.txt`); in brackets C (pass 112's
default) on the same seeds. Rows marked ° are 0 Myr six-seed medians from the 27 Nov review on A, not yet re-read.

| Measure | Model | Earth | |
|---|---|---|---|
| land, % of the globe | 27.8 (26.4) | 28.1 | close (2001–2006: 26.9 against C's 25.5) |
| low flat interior (four dry rings, centre < 500 m, relief < 300 m), % of land | 5.1 (6.9); marine 6.3 | 14.2; marine 15.7 | **main failure** |
| land below 200 m among land ≥ 300 km from water, % | 6.1 (9.9); marine 14.0 | 19.4; marine 22.5 | **main failure** |
| same, distance from the main water body only, % | 13.0 (16.8) | 22.0 | short |
| land ≥ 300 km from water / from the main water body, % of land | 47.7 / 58.3 (45.5 / 56.4); marine 57.8 | 62.1 / 68.6; marine 66.1 | short |
| land–water crossings per Mkm²; one-cell holes / islands | 39.8; 245 / 260 (42.6; 186 / 272); marine 33.2; 1 / 258 | 19.1; 13 / 29; marine 17.9; 0 / 28 | rough (islands) |
| shore step (median height jump across a land–water edge) | 239 m (368) | 132 m | steep, much closer |
| water 0–200 m deep, % of water | 5.8 (3.7) | 6.8 | close |
| land median above sea, 0 Myr (`three_factor`) | 536 m (429) | 380 m | **middle high** |
| land p99, m ° ; top 1% of the surface on the datum, 0 Myr (`hyps`) | 3,066 ° ; 2,458 m (2,034) | 4,680 ; 2,461 m | top short ° |
| land above 4 km, % of land; largest connected area above 4 km ° | 0.15; 0.08 Mkm² | 1.90; 2.10 Mkm² | no plateaus |
| median height of continent at 60–65 km total crust, 1° cells ° | 2,855 m | 4,023 m | thick crust stands low |
| crust ≥ 30 km below the datum, share (diagnostic, window) | 0.219 (0.284) | 0.112 | low tail, back to A's level |
| continental crust area / median thickness ° | 39.5% / 37.3 km | 38.4% / 37.0 km | good |
| ocean floor production (plate pieces T4) ; floor < 10 Myr ° | 4.70 (5.30) km²/yr; 47.4 Mkm² | 3.37; 29.9 | renews too fast |
| deep-floor neighbour difference ° | 39 m | 77 m | too smooth |
| crystalline continent lost, elapsed 250 → 500 Myr (seeds 1001 / 1002) ° | 16.7 / 10.7% | — | late drift |

## Open problems (plate stage), in order

1. **The land's middle stands high and the interiors have lost their lowlands.** Pass 117 traced it to the low side's
   crust: the lowest land is thin coastal crust, and interior lowlands on normal crust are missing. Pass 118: that thin
   crust has no single carrier. Pass 119: normal-crust land's middle stands high on the field and thin L (lead). Passes 120–121: the margins'
   thinning is back-arc extension and forearc erosion, both at Earth's rates; the support side is the lead. Thickening through Lamb's flat stretches
   (+13 km of mean L from collisions) is still real; read it with the spread.
2. **Rough coastlines and missing inland lowlands.** C moved every "where it is" measure toward Earth (holes −49%,
   crossings −19%, low flat interior +3.8 points, far low land +6.6 on 2001–2006), but the gaps stay large (above).
   Part of the far-lowland gain rests on C's low lithosphere term: the pass 114 arm takes back 2.4–3.8 points of it.
   C's shoreline costs went with the thermal-age fix (shore step 239 m, shallow water 5.8%); one-cell holes rose to 245
   (Earth 13). Read inland distance with both water definitions side by side.
3. **Plateaus: thick crust stands low and the thickest roots are missing.** There is more 60–65 km crust than on Earth,
   standing 1.2 km lower; there are no 70–80 km cells (Earth 0.81 Mkm²); 45–50 km crust already stands higher than
   Earth's. Pick the broadest sustained collision by its incoming volume and duration before reading elevation. Book
   flux, root growth, spreading, foundering (65 km, τ 10 Myr) and the 'pressure' density (an upper bound). It shares
   the vertical-support question with item 1. Not a Tibet per seed.
4. **The ocean basin.** Too much young floor while ridge length matches Earth's. Integrate normal opening × ridge
   length against the created area and the age cohorts first. The deep floor is too smooth within age: a separate
   problem, with no further age–depth fit. All ocean–ocean convergence is trench (instant initiation).
5. **Long runs** (pass 116, journal 162). The crust loss is booked: crystalline erosion rises with the collisions while
   arcs add about a third of Earth's ~3 km³/yr (−3% at 250 Myr, −21% at 1 Gyr on today's default). Plates multiply
   without bound (8 → 112 in 1 Gyr), and nothing gathers continents once the breakup schedule holds Earth's present rate.
   Self-made lithosphere stays thin within 1 Gyr (the age table's shape). Leads, nothing built: arc crustal addition
   against Earth's, the split and piece rules against merging, what closes oceans. 2.7 Gyr needs a secular model.
6. Parked: the dynamic topography's placement; the passive edge (0.56× Earth's length) and the breakup lottery; the
   plate pieces' T2 / T3 / T4 marked FAIL under C (scored).

## Later stages (recorded, not worked on now; journal 151 §6, `planet-ideal-flow.md` S4 / S7)

- **Landscape: the largest loss in the finished terrain.** On seed 1001's chain, places above 3 km on the plate
  parent stand at 4,448 m with forcing alone and 638 m finished. On Earth the law overpredicts basin denudation 11.4×
  (8.4× without the slope cap), and the present erodibility is applied through all 30 Myr. First, when the stage
  resumes: test the incision law on Earth (the 11.5 km cell's spatial support; residuals by runoff and steepness), then
  replay the belts at parcel-time erodibility on two seeds.
- **A secular model for very long runs (user, 28 Nov: "at some later time")**: a cooling mantle and growing continents,
  for a 2.7 Gyr run from the start of global plate tectonics (journal 162 §3). Deferred, not rejected.
- **Meso:** to be redone; freeze Earth's test regions, classes and preprocessing first.

Corrections queued from the 22 Nov review: `gotchas.md`, last section.

## Where things are

| What | Where |
|---|---|
| working rules | `CLAUDE.md` (repo root) |
| decisions (one row each), the journal (one file per pass), traps | `decisions.md` and archives, `journal/`, `gotchas.md` |
| code, scripts, data, commands | `docs/project-map.md` |
| the independent reviews (22 and 27 Nov) and their probes | `docs/review/`, `outputs/review-astra/` (`2026-11-27/` for the second) |
| probes of each pass | `outputs/planet-calibration/precheck-pNNN-*/` (the pass's journal names its folder) |
| sweeps and their reviews | `outputs/planet-calibration/sweep-*/`, `reviews/` inside; one root `.cmd` each |
