# Pass 114: the frozen prediction for `therm_read` 'nearest' (written 28 Nov before the Thermal Read Sweep started)

Change: under `remap_rule` 'overlap', the composition reads the lithosphere's thermal age at the nearest plate node
(`therm_read` 'nearest') instead of the nine-point mean ('remap', as built), so the write-back of a changed age returns
the parcel's own age plus the event's change. Control: today's PARAMS (C, `therm_read` 'remap'). 250 Myr, saved every 5
Myr in the last 40, threads 2. The development seeds 1001–1006 and the confirmation seeds 2001–2006 run in the same sweep
file; the development seeds are read first; **this prediction decides on 2001–2006** and is not changed after the
development seeds are read.

Read as pass 112's: the six-seed mean of the paired differences arm − control over the window −40 … 0 Myr; geography by
`planet_reviews.geography` (`reviews/geography.txt`); the column by `precheck-p114-therm/column_pair.py` (pass 113's
Stage 1 for two arms). The endpoint 0 Myr is reported beside it, not deciding.

Source of the ranges: `geo_counterfactual.py` / `.txt` (development seeds of the Transfer Sweep): C's continental
lithosphere term shifted uniformly to A's continental mean, sea re-solved for the same water, every geography measure
re-read. Shifted − C, six-seed mean (sd): land +1.89 (0.54); crust ≥ 30 km under the datum −0.077 (0.057); low land among
far land −7.36 (4.12); land–water crossings −4.10 (1.32); shore step +90 (34) m; islands −71 (24); holes +24 (16); low
flat interior −0.73 (0.56); far land from the main water body +2.85 (0.80), and the low share among it −10.4 (5.3);
water 0–200 m deep +0.33 (0.95). Continental mean L: A − C = −16.6 km (6.0). The prior is uniform over the continent; the
arm's change is not (the write-back acts where ages change: rifts, belts, collisions), and the real runs diverge, so
the paired spread of real runs (land C − A sd 1.3–1.4) is wider than the prior's. The ranges are the prior's mean, widened
toward zero and beyond by about 2.5 × that spread / √6, rounded; signs are the claim where the prior is clear.

| measure | predicted change, arm − control, window, six-seed mean, 2001–2006 | deciding |
|---|---|---|
| land fraction, % of the globe | +0.5 … +3.5 points | yes |
| crust ≥ 30 km under the datum, share (`column_pair`, D30 `under`) | −0.02 … −0.15 | yes |
| continental mean lithosphere L, km (`column_pair`, cont `L`) | −5 … −30 km | yes |
| low land among far land (≥ 300 km from any water), % | −0.5 … −13 points (down: C's gain partly rests on the low lithosphere term) | yes |
| land–water crossings per Mkm² | −0.5 … −8 | yes |
| shore step, median, m | +10 … +180 m (worse) | yes |
| islands | down | reported only |
| one-cell water holes | no claim on the sign (prior +24, sd 16) | reported only |
| low flat four-ring interior, % of land | no claim (prior −0.7) | reported only |
| far land from the main water body, % of land / low share among it | up / down | reported only |
| water 0–200 m deep, % of water | no claim | reported only |

The prediction holds if all six deciding lines fall inside their ranges. A failed line is reported, the terrain claim is
not made, and the failed line is the next thing to read.

Adoption does not depend on this prediction. Averaging an inverse-table clock is a numerical artefact with no physical
counterpart (pass 113, journal 158), so `therm_read` 'nearest' is a defect fix: it is adopted if it passes every veto on
both seed sets (V1 pytest; V2′ elevation gates ±300 m on 6 of 6 seeds; V3 ledgers close; V4 detached area ≤ 0.01; V5
highest node ≤ 8,850 m or no higher than the control's; the basement invariant: no oceanic node below 6,999 m in any
snapshot; no RuntimeWarning or nan in any run.log). A measure that gets worse under it is the next problem, and the
prediction says in advance which ones are expected to.
