# Pass 113: why the continents stand lower under C — the rule (written 28 Nov before any run or read)

C = the default since pass 112 (`remap_rule` 'overlap', `rift_area` 'plates'); A = the comparison arm ('nearest',
'world'). Development seeds 1001–1006 only. The confirmation seeds are not read in this pass.

Symptom on 2001–2006 (pass 112): land −2.39 points, crust ≥ 30 km under the datum 0.25 → 0.34. On 1001–1006: land
−0.87 (sd 1.32), under the datum 0.193 → 0.291. This pass measures, on the development seeds, which column term carries
the lower level and, inside the lithosphere, which process.

## Stage 1: which column term (`column_split.py`; existing snapshots, no runs)

Source: `sweep-20261127-192554`, both arms, window −40 … 0 Myr (the nine saved snapshots), per-seed mean over the
window, then the six-seed paired C − A (mean, sd, seeds with the sign). The model's own column law
(`precheck-p82-stepback/common.py`): z on the datum = Airy of the crystalline crust + densification + sediment column
+ lithosphere term C + dynamic topography + rest (flexure, water load). Means over a domain add exactly.

Domains: D30 = continental, total crust + bulk sediment ≥ 30 km (the diagnostic's domain); also all continental crust.

Read:
- G = paired gap in mean datum level on D30; G_t for each term t; the sea level's gap; the share of D30 under the datum.
- Land counterfactuals on C (reported, not deciding: the development land loss is inside its noise): C's continental
  lithosphere term shifted by the same-seed, same-snapshot difference of the area-mean term on the continent (A − C),
  sea level re-solved for the same water volume over the fixed floor (no re-loading: an approximation, named so).

Decision (Stage 1):
- **S-lith**: G_C ≤ 0.5 G (the lithosphere term carries at least half the lower level), and G_C below −2 sem →
  Stage 2 picks the next arm.
- **S-other**: |G_C| < 0.25 |G| → the lithosphere is not the cause; the term with the most negative gap (beyond 2 sem)
  names the next arm. Stage 2 is reported only.
- Between: both are named; Stage 2 picks the lithosphere's part, and the next arm is the larger carrier.

## Stage 2: which process moves the lithosphere (`lith_budget.py`; replays)

Six seeds × both arms, 250 Myr, n = 217, `threads` 2, `NUMBA_NUM_THREADS` 2, `state()` after every step (as the sweep
runs). The observer wraps methods and copies arrays; it changes no value.

Integrity check (before anything is read): each replay's 0 Myr `elevation_m` and `lithosphere_age_myr` equal the
sweep's snapshot exactly. A replay that differs is void and the stage is not read.

Budget, per step, on plate parcels (plate id + raster node; a split's new plate keeps its parent's parcels;
merge and piece transfers count as selection), live continental before and after the step. L = the frame's
thickness of the thermal age (a NaN age counts as the reference, as `elevation_term` reads it). Area-weighted, as the
contribution to the continent's mean L (km; × 10.753 m/km = the lithosphere term's change on dry land, m):

1. cooling: L(t1 − therm0) − L(t0 − therm0);
2. write-back mixing: L(world value as gathered) − L(therm0), on parcels the write-back writes (zero under 'nearest'
   by construction: a non-zero there marks a writer mismatch and voids the stage);
3. rift new crust; 4. rift stretching; 5. back-arc stretching; 6. belt thickening; 7. foundering and arc resets;
8. floor-to-continent conversion; 9. collision thickening; 10. belt resets — each the change of the writer's world
   value across that sub-step, in step order;
11. other: any change on a parcel the chain does not explain (backarc strips, merges onto live nodes);
12. selection: Δ(mean L of the plates' live continent) − Σ 1–11 (births, deaths, area change).

Also, every 10 Myr: the display offset, world continental mean L (what the map stands on) − plates' owned continental
mean L.

Bands: "other" ≤ 10% of the largest cause per arm (else the attribution is incomplete and says so). Paired excess
E = (C's cumulative change in mean L + C's display offset at 0 Myr) − (A's same); e_c the same difference per cause
(selection and display as causes).

Decision (Stage 2), read only after the integrity check:
- mixing (2 + the display offset) ≥ 0.5 E → next arm: the thermal age read and written at the nearest plate node
  under 'overlap' (as crust type and orogeny age already are; journal 150 §5 candidate (i));
- thickening (6 + 9) ≥ 0.5 E → next arm: thickening kept in L, not through the inverse age table on Lamb's flat
  stretches (candidate (ii));
- stretching and resets (3, 4, 5, 7, 10, with their sign: less thinning / fewer resets under C) ≥ 0.5 E → next arm:
  the lithosphere's stretching under `rift_area` 'plates';
- selection ≥ 0.5 E → next arm: which continental parcels survive or are born under C (named from the split);
- none ≥ 0.5 E → the two largest are named; the next arm is the largest.

A pass ends with this checkpoint read and the next arm named; no setting changes in this pass.
