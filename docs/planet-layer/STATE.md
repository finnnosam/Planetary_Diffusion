# Planet layer: current state

**As of 3 Dec 2026, after pass 135 and Astra's review (journals 190–191).** Rewrite this file at the end of every pass so it is true; keep it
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
- **Recent (journals 175–186):** flexed law too steep and wide on Earth's columns (122–123); ledger fixes (125–126);
  deep low basins dug by booking the kernel's change as solid thickness (129–131); `kernel_units` 'column' adopted (132).
- **Pass 133 (188):** the crust–L pairing is not the cause; lead: the deep interior's L level (−33 m).
- **Pass 134 (189): local Airy for thickened crust not adopted** (`sweep-20261202-204309` / `-211448`): vetoes pass,
  coast as predicted (crossings −3.2, islands −38, holes −53 on 2001–2006), but the land median 527 → 708 m
  (P4: −30). Belt erosion −2/3, thick crust kept; lowlands, shore step, shallow seas worse. Built and off.
- **Pass 135 (190) and Astra's review (191):** the rise sits on ordinary-crust interiors, two thirds of it a sea
  104 m lower (less sediment reaches the ocean). Belt erosion against OCTOPUS: local Airy too slow on every weighting
  (52–93 m/Myr); the control reads 145, 261 or 1,016 against Earth's ~270–305 depending on the height weights, so
  journal 190's "both too slow" is withdrawn for design. Robust: by height the control is a third of Earth's below
  3 km and four times above, and its belts have less ground above 3 km (6% against 15%).
- **Next: the independent review, with the erosion question as its focus, in a fresh chat** on `reviews/README.md`
  (brief written 3 Dec in `reviews/BRIEF.md`; user: not in the working session). Then pass 136
  (Astra): the column-aware kernel (`_erode_column`) on Earth's surface on n = 217 over the OCTOPUS footprints (the
  polygon sampler), gross removal apart from net loss. If the reversal by height survives: how erosion depends on
  slope and relief at 46 km. If not: how much high, steep terrain the belts hold. No arm before that.
- A two-arm sweep borrowing five controls takes 26–31 min. Next pre-check seed 1038. Last default change: pass 132.
  Seed 2001 stays a confirmation seed. Independent review last 28 Nov; the next is due, in a fresh chat.

## The model

`PARAMS` in `packages/planet-tectonics/src/planet_tectonics/params.py` are the model (a bare `simulate_plates`
run): n = 217 (46 km), 1 Myr steps, 250 Myr from a supercontinent; values' sources in `docs/planet-parameter-audit.md`.
Since pass 112 the world reads the plate rasters by conservative remapping ('overlap'; thermal age at the nearest plate
node since 115). The return is material-aware and closed per plate; the rift strains by the opened area. Elevation:
thickened crust, its densified root and sediment on a Te 30 km plate; thinned crust, L and the field local. Merges
carry hidden suture crust into the plate above; isolated hidden nodes keep their column (passes 125–126). Surface
processes carry solid volume; each node's surface follows its column (pass 132). Old runs: `crust_review.PREDATING`.

## Scorecard against Earth (headline)

Window rows: six development seeds, mean over the saved snapshots −40 … 0 Myr, pass 132's default
(`sweep-20261202-180712/kernel_units-column`, `reviews/geography.txt`); in brackets 'surface' (pass 126's default) on
the same seeds. Rows marked ° are 0 Myr six-seed medians from the 27 Nov review, not yet re-read.

| Measure | Model | Earth | |
|---|---|---|---|
| land, % of the globe | 27.2 (26.8) | 28.1 | close (2001–2006: 27.0 against 27.4) |
| low flat interior (four dry rings, centre < 500 m, relief < 300 m), % of land | 5.3 (5.5); marine 6.9 | 14.2; marine 15.7 | **main failure** |
| land below 200 m among land ≥ 300 km from water, % | 6.7 (7.0); marine 13.1 | 19.4; marine 22.5 | **main failure** |
| same, distance from the main water body only, % | 12.2 (14.6) | 22.0 | short |
| land ≥ 300 km from water / from the main water body, % of land | 49.4 / 58.0 (46.4 / 58.2); marine 57.5 | 62.1 / 68.6; marine 66.1 | short |
| land–water crossings per Mkm²; one-cell holes / islands | 32.5; 177 / 238 (40.9; 237 / 297); marine 28.3; 0 / 236 | 19.1; 13 / 29; marine 17.9; 0 / 28 | rough |
| sub-sea basins, 0 Myr (pass 129) | 209 (287) | 32 | too many |
| shore step (median height jump across a land–water edge) | 198 m (242) | 132 m | steep |
| water 0–200 m deep, % of water | 5.6 (5.8) | 6.8 | close |
| land median above sea, 0 Myr (`three_factor`) | 535 m (525) | 380 m | **middle high** |
| land p99, m ° ; top 1% of the surface on the datum, 0 Myr (`hyps`) | 3,066 ° ; 2,458 m (2,034) | 4,680 ; 2,461 m | top short ° |
| land above 4 km, % of land; largest connected area above 4 km ° | 0.15; 0.08 Mkm² | 1.90; 2.10 Mkm² | no plateaus |
| median height of continent at 60–65 km total crust, 1° cells ° | 2,855 m | 4,023 m | thick crust stands low |
| crust ≥ 30 km below the datum, share (diagnostic, window; pass 115) | 0.219 | 0.112 | low tail |
| continental crust area / median thickness ° | 39.5% / 37.3 km | 38.4% / 37.0 km | good |
| ocean floor production (plate pieces T4, −100 … 0 Myr) ; floor < 10 Myr ° | 5.04 (5.46) km²/yr; 47.4 Mkm² | 3.37; 29.9 | renews too fast |
| deep-floor neighbour difference ° | 39 m | 77 m | too smooth |
| crystalline continent lost, elapsed 250 → 500 Myr (seeds 1001 / 1002) ° | 16.7 / 10.7% | — | late drift |

## Open problems (plate stage), in order

1. **The land's middle stands high and the interiors have lost their lowlands.** The lowest land is thin coastal
   crust from margin rules at Earth's rates (passes 117–121); normal-crust land stands high on the support side. Pass
   123: on Earth's own columns the model's flexed law is twice too wide and too steep on ordinary crust; thickened
   crust as a top load on the Te 30 km plate is the largest widening; at local Airy (pass 124) the belts erode less
   and the middle rises on seed 1033. Pass 132's solid booking raised the median a little further (+10 / +27 m).
   Pass 133: the crust–L pairing within settings is not the cause (already stronger than Earth's).
   Pass 134: local Airy on six seeds cuts belt erosion by two thirds and raises the median 150–180 m (not adopted).
   Pass 135: belt erosion is wrong in shape by height; its level against Earth depends on the weighting (191).
2. **Rough coastlines and missing inland lowlands.** C moved every "where it is" measure toward Earth (holes −49%,
   crossings −19%, low flat interior +3.8 points, far low land +6.6 on 2001–2006), but the gaps stay large (above).
   Part of the far-lowland gain rests on C's low lithosphere term: the pass 114 arm takes back 2.4–3.8 points of it.
   Pass 132's solid booking cut holes, crossings, sub-sea basins and the shore step (198 m) by a fifth to a third;
   the 209 sub-sea basins (Earth 32) are no longer the conversion's work. Flexure carries the node-scale coast features
   (pass 107). Read both water definitions side by side.
3. **Plateaus: thick crust stands low and the thickest roots are missing.** There is more 60–65 km crust than on Earth,
   standing 1.2 km lower; there are no 70–80 km cells (Earth 0.81 Mkm²); 45–50 km crust already stands higher than
   Earth's. Pick the broadest sustained collision by its incoming volume and duration before reading elevation. Book
   flux, root growth, spreading, foundering (65 km, τ 10 Myr) and the 'pressure' density (an upper bound). On Earth's
   columns the shortfall depends on the lithosphere product as much as on densification (pass 123). Not a Tibet per seed.
4. **The ocean basin.** Too much young floor while ridge length matches Earth's. Integrate normal opening × ridge
   length against the created area and the age cohorts first. The deep floor is too smooth within age: a separate
   problem, with no further age–depth fit. All ocean–ocean convergence is trench (instant initiation).
5. **Long runs** (pass 116, journal 162). Crystalline erosion rises with the collisions while arcs add a third of
   Earth's ~3 km³/yr (crust −3% at 250 Myr, −21% at 1 Gyr); plates multiply without bound (8 → 112 in 1 Gyr); nothing
   gathers continents; self-made lithosphere stays thin. Leads, nothing built: arc addition, split and piece rules
   against merging, what closes oceans. 2.7 Gyr needs a secular model.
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
| independent reviews: the harness (procedure, brief) and new reviews | `reviews/` (`README.md`, `BRIEF.md`, `YYYY-MM-DD/`); earlier ones in `docs/review/`, `outputs/review-astra/` |
| probes of each pass | `outputs/planet-calibration/precheck-pNNN-*/` (the pass's journal names its folder) |
| sweeps and their reviews | `outputs/planet-calibration/sweep-*/`, `reviews/` inside; one root `.cmd` each |
