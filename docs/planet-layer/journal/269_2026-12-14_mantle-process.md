# 14 December 2026 · Separating mantle flow from imposed relief

This is a separate simulator-design investigation requested during
[pass 207](268_2026-12-14_pass-207.md). Keep its evidence and decisions separate.
A better fit on one Earth map cannot justify a new mantle model.
The following tests were declared in the pass journal before
starting the first experiment, and moved here for that separation.

## Isolate the slab prediction, without moving sea

The user flagged concern about the random forcing itself. It
contributes 80.7% of the expected harmonic **power** after the
handover, not of all terrain or of its error. The source is
[Valentine & Davies 2020](https://doi.org/10.1029/2020GC009240).
The air-loaded observed residual is an indirect constraint, and
[Davies et al. 2019](https://doi.org/10.1038/s41561-019-0441-4)
show why some shorter wavelengths can come from the lithosphere.
The remainder after the slab predictor is poorly explained, not
necessarily an independently moving mantle anomaly. Preserve the
existing scaling of the physical slab prediction. Do not allocate
100% of the measured spectrum to the slab map to hide a shortfall.
Keep slab advection, plume swells, volcanic output, emergence and
erosion active.

1. The cleanest comparison for the pass 206 **process** is to
   change only what the initial field hands over to. Same initial
   map, material including cover, hot spots, thermal ages, empty
   slab record, stages and sea. Keep the initial measured part
   through the original fade. Suppress the unplaced partner only.
   Pair this with the unmodified control. Test the 200 Ma remnant
   too, in a two-by-two comparison. Inspect early, last 30 Myr and
   modern lowlands, neighbours, profiles, palaeomaps, highland excess,
   median land and continental datum. The random component which
   remains in the initial condition is a separate question.
2. For a run with **no imposed background at any date**, use
   the existing, aligned 500 → 250 Ma trench history from pass 173.
   Reproduce the off-the-shelf inherited and inherited `--slabs-only`
   starts. The latter still uses a random draw for placing initial
   cover. Also remove the random term *before cover is assigned*,
   re-infer the exact same relief targets, and check that the slab
   predictor and hot spots are unchanged. Compare to excluding it
   after cover, and to the same initialized material with the
   background enabled in the future. Verify there is no accidental
   renormalization of the slab signal. Check the cover regression
   for degeneracy before interpreting the fresh start. Do not
   introduce artificial compensation for missing power.
3. If the random field is a large causal error, keeping the
   starting columns should remove at least half of the late
   regional mean deficit and the late deficit *volume* for two of
   three basins with no increase in the third. To call it a
   useful lowland fix also require the positive-through-200 m
   and height checks above, comparing both map scales. Report
   excess dry/high land and the missing power even when flooding
   improves. Check the alternative start and same-start controls,
   and use independent prescribed fields before claiming a general
   improvement. Keep a versioned, viewable prescribed comparison.
   This test cannot validate a universal setting by itself. Prior
   [pass 174](235_2026-12-12_pass-174.md) found a land area/median
   trade-off under different motion/starting assumptions.


## Fixed response to changing slab buoyancy

A second distinction matters even with the random residual
omitted. The current measured law rescales each nonzero degree
of the mantle-flow output back to a prescribed amplitude at
**every step**. For a fixed load geometry, doubling a density
anomaly then changes neither its height nor its associated
placed velocity. Near an empty record, admitting even a trace
of material can give a full-sized signal. Test a response that
can actually grow and decay with each load. Do not change the
Stokes kernel, the sinking law, the hot spots, the observed
power data or the prescribed regional experiments.

Use the extant modern Earth **E3** calibration of
[journal 136](136_2026-11-21_pass-101.md) and its nonnegative
degree correlations. Recompute the present raw harmonic
amplitudes from the archived E3 load layers with the model's
thermo law and viscosity. Test agreement against the previously
saved coefficients. Use a **fixed** multiplier for degree l,
sqrt(P_VD,l × share_l / P_E3,l), air-loaded on both sides.
Degree zero and unsupported degrees stay zero. This matches the
existing slab contribution only on that calibration history.
It is a linear filter on simulated density anomalies. It neither
recovers all actual mantle structures nor supplies the unexplained
residual. It still uses an empirical calibration. The reference
Earth and orientation have no other role. Never determine a gain
from terrain, including from the prescribed historical series.

First compare the three laws on an empty, weak, unit and doubled
record, and on two independent records and their sum. Expect
exact zero for empty, additivity and proportional surface relief
and corresponding velocity to within relative 1e−8 on nonzero
tests, exactly the same pass-101 Earth calibrated pattern and
spectrum to numerical precision, and no change in live hot
spots, raw solution, or slab mass. Check for extreme gains on
the weak high degrees. Test the calibrated response on the
independent existing 500 → 250 Ma record and all 250 steps of
the ordinary prescribed run. Inspect degree and RMS histories.
Treat an RMS larger than the whole observation sustained over
the last 40 Myr or an isolated degree with RMS persistently above
the whole observed RMS as a scaling failure before proposing an
option. Check an initialized model before using the cover
regression, the first 40 steps and stability of full historical
tests with no unplaced component at any date. Verify a true
restart and comparison to the existing laws. Only a successful
mechanism check warrants exposing an experimental option. This
is not an adoption study. No change to the default.


### Results of the isolated handover and response check

For the handover alone, starting from the identical 250 Ma
state, these are the full native reference cohorts. Each
window averages 31 snapshots from 30 through 0 Ma inclusive.
Averages do not represent independent samples. Areas in Mkm².

| Region | Mean submerged km³ over window | Mean height error, m | Area 0–200 m | Present mean z, m | Present area below sea |
|---|---:|---:|---:|---:|---:|
| Australia | 1,410,020 → 330,051 | 707 → 232 | 0.232 → 0.846 | −720 → −101 | 2.532 → 1.836 |
| Amazon | 610,811 → 106,376 | 312 → 133 | 0.838 → 1.890 | −21 → 19 | 1.532 → 0.839 |
| Paraná | 566,060 → 3,334 | 509 → 202 | 0.266 → 1.172 | −426 → 255 | 1.367 → 0.078 |
| Europe | 23 → 59 | 750 → 699 | 0.001 → 0 | 855 → 903 | 0 → 0 |

All three lowlands clear the first volume threshold here.
Nearby higher land height errors fall from 953 → 470, 540 → 508
and 812 → 513 m. The corresponding European error rises from
559 to 586. Present-day land 22.10 → 25.67% and final window
23.07 → 25.90%. Highest node 7,661 m. The result still floods
much of Australia and leaves Europe high. No attribution to a
change of slab physics can be made from that pair. The ordinary
slab amplitude rule is present in both.

`outputs/planet-calibration/precheck-p207-mantle/response.py check`
records the independent mechanism check in
`outputs/earth-mantle-207`. The archived unscaled E3 RMS is
644.98 m. The observed air equivalent is 405.44 m, the slab
term 177.92 m. The nonzero response factors span 0.00913–1.616
(maximum at degree 10). Applying the fixed response to the
500 → 250 Ma initialization gives 182.32 m from 633.01 m raw.

The strict component-by-component reproduction check of the
archived E3 harmonics fails. Peak discrepancy 0.000051 m,
relative L2 difference 1.38e−7, concentrated at the highest
degrees in the raw calculation. The propagator code and the
load layers match those used by the archived script. This
comparison crosses numerical environments. Keep the archived
calibration and the discrepancy visible. On the archived E3
coefficients the fixed law reproduces the previous target power
to 1e−12 relative. On recomputed E3, the relative changes from
the ordinary calibrated solution are 1.61e−9 for height and
8.38e−12 for velocity. Splitting the load into independent
parts, the calibrated height sum differs by 99.69% under the
old per-step scaling and 2.55e−16 under the fixed response.
A mass factor of 0.001, 1 or 2 gives the same old output,
and precisely those three factors under the fixed law.


## Before cover assignment

`initials.py inherited slabs early response` reconstructs the
original pass 174 starts and then switches off the background
before assigning cover. The first inherited comparison using
the present interpolation missed the old 250 Ma snapshot by up
to 2.91e−11 m on near-zero heights. At an exact knot, easing
retains the cos(π/2) term. Arc interpolation returns the exact
map. Reconstructing the old clock with `residual_time=ease`
reproduced the original fits and **every shared 250 Ma array**
in both archived histories. Both clocks remain available.

The inputs are the same plate and age rasters, the same
500 → 250 Ma slab record and the same PALEOMAP reference. The
first two runs use identical sediment. The third changes when
the background is removed. In the fourth, the slab predictor
also uses a fixed response. Report absolute mean continental
cover differences from the inherited case, before the relief
inversion. R² is the pre-cap squared multiple correlation used
in the sediment assignment.

| Initial condition | Slab RMS m | Random field RMS m at inversion | Cover difference m | R² | Relief fit RMS m | Crystalline volume change % |
|---|---:|---:|---:|---:|---:|---:|
| Inherited, old calibration | 177.92 | 409.52 | 0 | 0.759 | 12.59 | −13.13 |
| Background off after cover | 177.92 | 0 | 0 | 0.759 | 31.38 | −12.19 |
| Background off before cover | 177.92 | 0 | 773.52 | 0.925 | 4.29 | −12.17 |
| Fixed response before cover | 182.32 | 0 | 751.20 | 0.904 | 4.27 | −12.27 |

All regressions remain below the 0.99 cap. Slab mass, raw
power, hot-spot swell, initial crust before inversion, thermal
ages and ownership agree. Removing the draw after initialization
leaves a material imprint. The nominally small change in
predictor has a very different interpretation when made before
cover assignment. The better starting fit cannot validate a
history. These runs all **use** the reconstructed relief target.
`outputs/earth-mantle-207/starts-inherited.csv` and `initial/`
retain the inputs, aggregate statistics and state signatures.


With the parent grid retained at 200 Ma the same experiment
gives window volumes 1,218,528 → 333,653 in Australia,
739,674 → 83,437 in the Amazon and 625,496 → 2,503 in Paraná.
Europe today 861 → 933 m. The initial perturbation and later
forcing interact. In particular, with the unplaced partner
omitted, retaining the parent **reduces** Australian 0–200 m
area in that window from 0.846 to 0.502 Mkm², a loss hidden
by looking only at the mean elevation. These are four cells
of one factorial, not independent worlds.

### Fixed response fails the history check

`response.py history` on the exact ordinary 250 → 0 Ma run,
without coupling this separate arm back into its history,
gives 771 m RMS on average at 40–0 Ma (719–831). The **whole**
observed RMS is 405 m. At present, degrees 1 and 2 alone
contribute 398 and 537 m RMS respectively. The full response
peaks at 845 m at 47 Ma. The unscaled solution reaches
2,806 m then and finishes at 2,534. The recorded surface-
equivalent mass at 0 Ma is 1.413e22 kg, compared with
4.070e21 kg for the independently reconstructed history at
250 Ma. Different histories, which makes this an indication
to check the input independently. **Reject the fixed response
as a simulator option** under the advance rule. No gain
adjustment on this series. No production flag.

### Check the slab supply separately

Compare closing length, integrated area, per-area thermal
mass and total input in kg against the existing resolved
trench history. Reconstruct the training history and a matched
modern comparison with the same dip, sink rate and source law.
Use the mantle frame and age sampling already on disk, record
coverage. Compare the actual classifier with the amount of
oceanic material removed. Audit the length convention in the
feed, especially where a collider and its edge can be read
more than once. Hold the fields fixed for the isolated accounting.
Call it an input problem if surface mass flux is at least 1.5
times the historical reference over a majority of the modern
100 Myr as well as in the sum. Separate length, speed and thermal
anomaly. Explain the largest term and test any book-keeping
correction at source before testing response. Keep this out
of the regional decisions. No calibrating the flux to a ratio.


Independently inventory material at consumption. Before the
normal return identify all oceanic plate cells scheduled for
removal. Record birth, area, source plate, host and address.
Use precisely the actual threshold for hidden sites, coverage
rule if present and isolated-hole exception. Rebuild the
consumed-pending change by world address. Require per-address
identity, unmodified prescribed hashes and no invented thermal
age. Compare the integrated anomaly with the node, contour
and E3 inputs under identical sinking and thermal laws. This
is an audit of the *source*. Loss of a hidden node does not
by itself prove that a slab reached the mantle.

Only form a directional load when there is a corresponding
positive trench classification. Try the last free crossing,
the first hidden frame and the removal frame. Match on both
donor and receiving plate IDs at each proposed crossing. Report
distances, the unlocated fraction and older isolated cells.
The neighbourhood for testing a crossing is the largest of
one closing step and the grid scale, plus one grid scale for
sampling. Keep remote matches separate. Compare residual
mass with a generous spatial tolerance too. Never place missing
mass on another plate to improve the fit. If less than 90% of
the actual thermal anomaly can be located, report any computed
response as conditional on that omission. A flux ratio near one
does not establish a good model. Check the present spatial
field against independent observations and the earlier power
bounds. No adaptive gain and no change to any regional trial.


## Supply comparison

`supply.py history` reconstructs the E3 history from the archived
Müller et al. plate rotations and resolved trenches with the
saved ocean ages. This is a model-based reference separate
from the live trench classifier. It shares reconstruction inputs
with the prescribed motion. It is not an observation of mantle
mass. It recovers the archived deposited, remaining and exited
mass. `supply.py live --start 250` reproduces the prescribed
states and the actual mass added to the record at every step.
A second reading keeps the same positive, oceanic, classified
sites and speeds but measures their contour length on the
plate grid. It never enters the dynamics.

Compare matching departure ages 249 through 1 Ma. Both series
start empty at 250 Ma. The reference has a further 0 Ma entry
which has no corresponding departure in this run. The live
mass is 3.179 times E3 over those 249 stages. It exceeds the
1.5 threshold on 239 of them. With contour lengths those
figures are 2.099 times and 230 of 249. At the final 1 Ma
departure the three masses are 1.165, 5.325 and 3.591 × 10¹⁹
kg for E3, ordinary sites and contours respectively.

Over the last **100** common departures, length is a time
average, closing speed is weighted by length, mass per unit
area is weighted by swept area and total thermal excess is
summed. Every stage exceeds 1.5 times E3 under both simulated
length readings.

| Source | Closing km | mm/yr | Mkm² per Myr | 10⁶ kg/m² | 10²¹ kg | Ratio to E3 |
|---|---:|---:|---:|---:|---:|---:|
| E3 | 48,453 | 69.59 | 3.372 | 4.993 | 1.683 | 1.000 |
| Live input | 178,613 | 71.64 | 12.795 | 5.394 | 6.902 | 4.100 |
| Contour | 106,397 | 74.49 | 7.925 | 5.463 | 4.329 | 2.572 |

The factor 4.100 separates into 3.686 for counted length,
1.029 for speed and 1.080 for thermal excess per area.
The length count is the largest contributor. Including even
the closing E3 segments without a usable ocean age gives
54,675 km and 3.654 Mkm² per Myr, far below the contour
reading. Missing ages do not account for the difference.
No mass was assigned to those unknown ages. The comparison
clears the predeclared input-problem threshold. There is no
reason here to divide the output by four. Counting the
physical source correctly must precede any change of gain.


### Ocean material actually removed

`consumed.py --start 10` and `consumed.py --start 250` finished.
An early bookkeeping check held a reference to a mutable array.
Taking the independent starting sum **before** the update fixes
that diagnostic. Reconstructing the pending consumption after the
return now agrees exactly at every world address. It includes
the actual hidden-step threshold and the isolated-site exception.
The 250 steps match the public-state hashes and fixed water.
On their ten shared steps the two replays give identical counts,
area and mass removed. `totals.py` also recovers the area booked
in the independent live supply reading for every step.

At departure age t, compare the removal at t − 1 with the
trench input at t. There are 666,142 removed oceanic sites in
the entire run, including 283,205 over the last 100 steps.
Sites count events. A plate position can be used again.

| Matched departures | Mean removed Mkm²/Myr | 10⁶ kg/m² | Removed 10²¹ kg | Ratio to E3 | Steps at least 1.5 times E3 |
|---|---:|---:|---:|---:|---:|
| 249–1 | 4.814 | 5.756 | 6.899 | 1.344 | 88/249 |
| 100–1 | 5.078 | 5.459 | 2.772 | 1.647 | 75/100 |
| 40–1 | 4.467 | 5.500 | 0.983 | 1.561 | 24/40 |
| 1 | 4.010 | 5.669 | 0.0227 | 1.952 | 1/1 |

In the last 100 steps the live slab input is **2.49 times**
the anomaly carried by ocean material actually removed. Even
the contour estimate gives 1.56 times that inventory. The
removed inventory itself is above the registered 1.5 threshold
relative to E3 in the last 100 steps, though not over the full
record. Its last-100 mass includes 4.54% hidden longer than
four steps, 1.33% older than 250 Myr and 0.86% with no previous
free address recorded. The categories can overlap.

This is a source discrepancy before solving for mantle response.
The mass at removal has **not** been matched to a positive
trench with a verified plate pair and direction. An available
previous coordinate does not establish that match. No new
slab load or gain was put into the simulator. See the
[separate follow-up](../follow-up-207.md#separate-simulator-question).

### Reproduction and saved evidence

The accounting scripts are in
`outputs/planet-calibration/precheck-p207-mantle/`. Run from
the project root with the project's virtual environment,
`PYTHONPATH=.` and two Numba threads. They use the pass 207
verified control, pass 49–50 E3 archive and pass 173 prehistory
in `outputs/earth-history-173/prehistory/slabs.npz`. The
pass 174 comparisons require `outputs/earth-support-174`.
The prior checks were `response.py check`, `response.py history`
and `initials.py inherited slabs early response`. The original
and parent-grid handovers use the regional probe directory's
`handover.py`, respectively without and with `--parent`.

In `outputs/earth-mantle-207`, use `supply-e3.csv` and
`supply-250.csv` from `supply.py history` and
`supply.py live --start 250`. Each `supply-250/TTT.npz`
is indexed by departure age. The corresponding
`removed-250/TTT.npz` uses arrival age. It includes removal
coordinates and the sampled trench cells in that state. Read
`removed-250.csv` for their totals, `totals.csv` for the three
input estimates and `totals.py` for the matched inventory
calculation. All data stay local. No production switch was
added for the rejected response.
