# Prescribed Earth diagnoses after pass 204

These are the next investigations requested on 13 Dec 2026.
Keep the [generated-world questions](follow-up-204.md) open separately.
The goal is to identify when and where the simulated history goes wrong
and reproduce the mechanism. Each case needs new simulations from
checkpoints. Global trends and an inspection of the existing maps alone
cannot close a case.

## How to investigate each event

1. Start from the corrected [Earth Motion pair](journal/259_2026-12-13_pass-198.md#complete-corrected-earth-motion-pair)
   in `outputs/earth-motion-198-conserved`. Use `forced` as the control.
   Define the region and nearby comparison areas on a matched grid.
   Check the reconstruction frame, land mask and resolution. Track both
   the geographic footprint and the material that ends up there, including
   changes of plate ID and cells transferred, buried or lost.
2. Locate the first divergence and the interval that contributes most to
   the present discrepancy. Restart before each interval and record every
   1 Myr step, including the states before and after plate reassignment,
   deformation, erosion and the elevation solve. Work farther back if the
   error is already present. Check the inferred 250 Ma start if necessary.
3. Use `scripts.earth_forced.verify`, `resume` and `drive`. Existing departure
   checkpoints are at 240, 130, 85, 51, 10 and 1 Ma. Make closer checkpoints
   in a separate run as needed. Reproduce the original history and all
   shared saved fields before branching. Preserve the original files.
4. Write the competing explanations, predicted local signatures and
   decision criteria in the journal before testing them. From the same
   departure run an unchanged control and a branch isolating one suspected
   process. Keep reconstructed rotations, starting material and water
   inventory fixed. Let the solver find sea level. Check material budgets,
   neighbouring regions, both raw and marine readings and whether the
   effect persists to the present. Use free motion as additional context.

## 1. Why do the Australian and South American lowlands flood?

Treat the two regions as separate cases with their own dates, checkpoints
and conclusions. Map where reference lowlands become submerged or fail
to emerge. Trace the first sustained flooding, any later recovery and
the opening or closure of connections to the ocean. Distinguish marine
inundation from an enclosed depression and from missing continental crust.

For each affected basin, measure the change in bed elevation against
the fixed datum and the change in solved sea level separately. Follow the
controlling sill, crustal thinning or loss, sediment supply and removal,
flexure and mantle support through the event. Replay the suspected step
and measure how much flooded area and connected lowland the branch recovers.

## 2. Why is the European Plain highland?

Trace profiles across the plain and adjacent uplands back to the first
excess height. Check whether the expected lowland material arrived,
was replaced during a transfer, rose in place or failed to subside.
Separate elevation against the datum from sea-level change. Compare
shortening, stacked crust, sediment, erosion and mantle support on the
same columns. Replay the implicated event and measure how much of the
excess height and highland extent it explains across the plain.

## 3. Why are the Himalayas too low under prescribed motion?

Test the equal-velocity premise directly. Along western, central and
eastern profiles across India, the Himalayas and Tibet, compare the
reconstructed relative velocity normal to the boundary with that actually
applied to the material on each side. Verify contact timing, plate
assignments, boundary orientation and cumulative convergence. Locate
any motion accommodated elsewhere or lost during reassignment.

Restart before contact and before the largest growth deficit. With the
same imposed rotations, trace how much convergence becomes shortening,
underthrusting and thickened crust, where that volume goes, how much
surface uplift follows, and what flow and erosion remove. Compare heights
before and after erosion. Measure ridge height, high-area extent and
plateau width against Earth at equal resolution. Check native peaks
separately to quantify how much the 1° display hides. If convergence
matches, isolate the first process where its conversion to relief fails.

## Evidence to retain

For Australia, South America, the European Plain and the Himalayas,
save a dated event timeline, regional maps and profiles, checkpoint
and replay commands, the local material and height budgets, and the
control versus branch difference. Report how much of the discrepancy
the tested mechanism explains and what remains. If evidence is
inconclusive, keep the case open and name the next discriminating test.
Any proposed production fix still follows the usual adoption rules.
