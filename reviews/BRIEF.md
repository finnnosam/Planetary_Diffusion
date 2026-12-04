# Review brief

<!-- The working session rewrites this file when a review falls due (about every 15 passes, or when several passes
make no progress on the target). Keep it neutral: what to look at and the question, never the project's current
answer. The reviewer reads it first (README.md, step 1). -->

**Written 3 Dec 2026, after pass 135.** Requested by the user and by Astra (the external reviewer, whose review of
commit `d2938f0` asked for the erosion question to go to an independent review).

## Today's default and its runs

- Model: `PARAMS` in `packages/planet-tectonics/src/planet_tectonics/params.py` at `HEAD`.
- Development runs of today's default (seeds 1001–1006, 250 Myr, saved every 10 Myr and every 5 Myr over the last
  40): `outputs/planet-calibration/sweep-20261202-180712/kernel_units-column/`. The sweep's standard reviews are in
  `outputs/planet-calibration/sweep-20261202-180712/reviews/`.
- The same model, re-run beside an alternative arm (identical on the shared outputs):
  `outputs/planet-calibration/sweep-20261202-204309/thickening_local_isostasy-False/`. Its alternative,
  `thickening_local_isostasy-True` (thickened crust at local isostasy instead of on the elastic plate; not adopted), is
  in the same sweep folder if a contrast helps.
- Unused seed for any fresh trajectory: 1038.

## Focus question

**Does the plate stage's current erosion kernel erode Earth's mountain belts at Earth's measured rates? Is its
dependence on height and relief right? Or do the simulated belts differ from Earth's in how much high, steep terrain
they hold?**

What to establish:
1. **The current kernel on Earth's surface.** Apply the kernel the plate default uses now (the column-aware path,
   `surface.py`, `_erode_column`, with PARAMS' values and its erodibility rule) to Earth's present surface on
   n = 217 for one plate step. Supply Earth-consistent inputs, or state the bounds you use instead. The older checker,
   `scripts/erosion_law_check.py` (`law_rate`, around line 44), calls an older, non-column path. Say whether that
   matters.
2. **The same footprints.** Read the kernel's rate over the OCTOPUS v2 basin footprints
   (`data/octopus/crn_int_basins.json`) with the existing polygon sampler, not basin centre nodes. The sampler is in
   `scripts/erosion_law_check.py` and in `outputs/review-astra/2026-11-27/basin_terms.py` (`lattice`).
3. **Gross against net.** Keep gross removal (rock and sediment removed from eroding surfaces within the step) apart
   from the net loss left at the end of a model step. Report both.
4. **By height and class.** Compare kernel and measurement by height band and by class (Bird 2003 orogens against
   other land). Report counts, medians of log ratios, and both area-weighted and unweighted summaries. Say whether the
   verdict survives a change of weighting. The basin sample is not spread over the land as its area is.
5. **The planet's belts.** Compare the planet's belts at 0 Myr with Earth's orogens on the same grid: their
   distributions of height, slope and relief. Is the planet's erosion shaped by the kernel's form, by the terrain it
   acts on, or by both?

Material to check, not to trust: the pass 135 probe `outputs/planet-calibration/precheck-p135-p4/` (`replay.py`,
`read_rates.py`). It compared replayed belt erosion with OCTOPUS basins by the basin centre's height. Read its method
and printout after your own first read.

Beyond the focus, report anything else in the code or data that bears on the target and looks wrong, ranked by how
much of the map it touches.
