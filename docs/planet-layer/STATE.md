# Planet layer: current state

**As of 29 Nov 2026, after pass 131 (journal 184).** Rewrite this file at the end of every pass so it is true; keep it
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
- **Recent:** passes 122–123 (Astra's tests 1–2): on Earth's columns the model's flexed law is too steep on
  ordinary crust and twice too wide (IQR 1,450 against 655 m). Pass 124: thickened crust at local Airy built, off, not
  swept (pre-check V3; belts at Airy erode a third as fast and the land's middle rose on seed 1033).
- **Passes 125–126:** two ledger defects fixed and adopted (`merge_hidden` 'stack', `isolated_hidden` 'keep'); the
  crust residual is now the update term alone. Highest node up to 8,187 m once (seed 2005).
- **Passes 127–129:** neither CRUST1.0's layered density nor the start's inherited spread explains the wide, steep
  column (lead: the planet's L rises 0.3–2.2 km per km of crust against Earth's ~3–4). The raw holes excess is a
  terrain defect: deeper, more frequent low basins near sea level (250–346 sub-sea basins; Earth 32).
- **Passes 130–131 (journals 183–184):** those deep low basins are dug by loose-cover erosion, not plate motion or
  flexure (frozen plates; holding cover by bedrock's threshold leaves 44–71 against 214–334). Their depth growth splits
  into the surface-to-column conversion (+1.61), the kernel's own pattern (+1.44) and between-step filling (−2.03):
  the kernel's surface change is booked as solid sediment thickness, exaggerating relief.
- **Next (pass 132): book the kernel's change in bulk units** (the solid change whose bulk height change equals the
  kernel's dz; the kernel's loose cover in bulk units), as a defect fix: rule and tests first, pre-check (seed 1036),
  sweep. Then the planet's thickness–L relation against Earth's (pass 128's lead).
- **For Astra (user, 29 Nov): bring the work since the third review once its stage is past**, likely after pass 132
  settles the erosion item. By then the review's list (journal 168) is worked through: items 1 (column on Earth:
  passes 122–123, 127–128), 3 (marine reading: journal 170), 4 (erosion churn: passes 130–132), and 2 tried (pass
  124). Item 5 (field and layout) is not started. The two ledger fixes (passes 125–126) are also new to Astra.
- A regular two-arm sweep borrowing five controls takes 23–25 min (launchers match `sweep-2026*`). Next pre-check
  seed 1036. Last plate default change: pass 126 (`isolated_hidden`). Seed 2001 was replayed once for
  integrity (pass 115, user's leave) and stays a confirmation seed. Independent review done 28 Nov (`docs/review/2026-11-28-review.md`); next ~pass 136.

## The model

`PARAMS` in `packages/planet-tectonics/src/planet_tectonics/params.py` are the model (a bare `simulate_plates`
run): n = 217 (46 km), 1 Myr steps, 250 Myr from a supercontinent; values' sources in `docs/planet-parameter-audit.md`.
Since pass 112 the world reads the plate rasters by conservative remapping ('overlap'; thermal age at the nearest plate
node since 115). The return is material-aware and closed per plate; the rift strains by the opened area. Elevation:
thickened crust, its densified root and sediment on a Te 30 km plate; thinned crust, L and the field local.
Merges carry hidden suture crust into
the plate above; isolated hidden nodes keep their column (passes 125–126). Old runs read with `crust_review.PREDATING`.

## Scorecard against Earth (headline)

Window rows: six development seeds, mean over the saved snapshots −40 … 0 Myr, pass 115's default; passes 125–126's ledger fixes
move none of them beyond the seeds' spread (`sweep-20261128-125543/therm_read-nearest`, `reviews/geography.txt`, `column_pair.txt`); in brackets C (pass 112's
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

1. **The land's middle stands high and the interiors have lost their lowlands.** The lowest land is thin coastal
   crust from margin rules at Earth's rates (passes 117–121); normal-crust land stands high on the support side. Pass
   123: on Earth's own columns the model's flexed law is twice too wide and too steep on ordinary crust; thickened
   crust as a top load on the Te 30 km plate is the largest widening; at local Airy (pass 124) the belts erode less
   and the middle rises on seed 1033.
2. **Rough coastlines and missing inland lowlands.** C moved every "where it is" measure toward Earth (holes −49%,
   crossings −19%, low flat interior +3.8 points, far low land +6.6 on 2001–2006), but the gaps stay large (above).
   Part of the far-lowland gain rests on C's low lithosphere term: the pass 114 arm takes back 2.4–3.8 points of it.
   C's shoreline costs went with the thermal-age fix (shore step 239 m, shallow water 5.8%); one-cell holes 245 (Earth
   13). Flexure carries the node-scale coast features (pass 107). Read both water definitions side by side.
3. **Plateaus: thick crust stands low and the thickest roots are missing.** There is more 60–65 km crust than on Earth,
   standing 1.2 km lower; there are no 70–80 km cells (Earth 0.81 Mkm²); 45–50 km crust already stands higher than
   Earth's. Pick the broadest sustained collision by its incoming volume and duration before reading elevation. Book
   flux, root growth, spreading, foundering (65 km, τ 10 Myr) and the 'pressure' density (an upper bound). On Earth's
   columns the shortfall depends on the lithosphere product as much as on densification (pass 123). Not a Tibet per seed.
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

- **Landscape: the largest loss in the finished terrain** (seed 1001: places above 3 km on the parent go to 4,448 m
  with forcing alone, 638 m finished; on Earth the law overpredicts basin denudation 11.4×). First, when it resumes:
  test the incision law on Earth, then replay the belts at parcel-time erodibility on two seeds.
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
