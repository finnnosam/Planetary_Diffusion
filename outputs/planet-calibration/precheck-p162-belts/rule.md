# Pass 162: the thick belts' volume budget (rule, written before any probe run)

GPT-6's G2 (journal 222): passes 134 and 161 trade roots against high land. Before another density trial, book what
delivers thick crust and what removes it, per belt, through time, and read removal against height.

## What is booked

Replays of the development seeds 1001–1006, steps −250 … −60 Myr unrecorded, then every step of −60 … 0 Myr
recorded (60 steps). Arms, all on today's code:

- **default** (`sweep-20261207-121816/merge_weld-shares_thermal_water_rule-below`);
- **D**, Deep Root arm D (`crust_density_rule` 'uniform', `eclogite_thick_m` 72,040; `sweep-20261207-154329`);
- **local**, `thickening_local_isostasy` True: pass 134's roots-kept case (on today's code; pass 134's sweep itself
  ran on pass 132's default and is the comparison for whether 'local' still keeps roots).

The default and D replays must be IDENTICAL to their sweep's snapshots at −60 and at 0 Myr (crust thickness and
elevation), which also shows the booking does not touch the run. 'local' has no reference run.

**The quantity.** The excess volume of crust above a thickness h, E_h = Σ area × max(T − h, 0) over the world's nodes,
for h = 50, 55, 60, 65, 70 km. E55 is the belts; E65 the roots. A global functional of the world field needs no node
correspondence, so every stage of every step is booked exactly, in the step's order:

| term | stage (sim.step) |
|---|---|
| flow | `crust_flow.flow` ('rey') |
| rift | `_rift` |
| margin | `_subduction_thickening` (arc and margin thickening, subduction erosion) |
| volcanic | `mantle.volcanic` |
| foundering | `eclogite_loss` |
| erosion | `_erode` (crust change only) |
| sediment-to-crust | `_sediment_basins_to_continent` |
| collision | the collision volume `_update_rasters` adds (dVc, spread by 'earth') |
| return | plate rasters after `_update_rasters` against the world after collision |
| events | backarc strips, pieces, merges, splits (plate rasters, end of step against after the update) |
| read | the next step's world read against the plate rasters at the end of this step (remap, hiding of overridden crust, plate overlap) |

transfer = return + events + read. The stage sum must reproduce the world's thickness after erosion exactly at every
step (the capture check); E's change over the window equals the sum of the terms by construction.

**Belts.** At each step's read, a belt is a connected set (node neighbours) of continental nodes with T ≥ 55 km. Each
belt node's stage changes, thickness, owner and its surface above the sea before erosion (the erosion solve's own
surface) are kept. Belts are linked from step to step by carrying their nodes with their plate's rotation; the
largest overlap links.

## Questions

- **Q1.** E55 and E65 budgets by term, −60 … 0 Myr, six-seed mean per arm; delivery = margin + collision + volcanic +
  sediment-to-crust + rift where positive; gross removal = the sum of the terms that remove.
- **Q2.** On the default, on belt nodes, the rates per unit area (m/Myr) of erosion, flow and foundering by surface
  height above the sea (< 1, 1–2, 2–3, 3–4, ≥ 4 km).
- **Q3.** Linked belts living ≥ 10 steps: over each belt's recorded life, the share of its delivered E55 each term
  removes, and its removal per unit E55 against its mean height.
- **Q4.** D and local against the default, paired by seed: E65 (window mean) and each term's removal time constant
  τ = window-mean E65 / the term's window-mean removal rate of E65.

## Reading rule

1. **Transfer first.** If transfer removes ≥ 25% of the default's gross removal of E55 (six-seed mean), transfer is
   named as a lead to dissect next (hiding of overridden crust is physical; remap smoothing is numerical), before any
   terrain arm.
2. **The roots' remover.** Among flow, erosion and foundering, the term X with the largest share of the default's
   gross removal of E65 is named if:
   (a) its share is ≥ 0.40;
   (b) it is also the largest at h = 60 and h = 70 km, and the largest on ≥ 4 of 6 seeds (sampling check);
   (c) **it holds the high land** only if its rate per unit area on belt nodes rises with height: the 3–4 km bin
   ≥ 1.5× the 2–3 km bin (pooled over seeds, the bin needs ≥ 500 node-steps; else read 2–3 against 1–2 km). Without
   (c), X is named as the roots' remover, not as what holds the high land.
3. **The trade-off (G2).** On each arm whose E65 differs from the default's in the same direction on ≥ 5 of 6 seeds,
   X's τ must move with E65 (shorter where E65 is lower, longer where it is higher) on ≥ 4 of 6 seeds. If it does, X
   is the trade-off term. If it does not, the arm's E65 change is read against delivery and the other removers, and
   the term that moves with E65 on ≥ 4 of 6 seeds is reported in X's place.
4. **No term reaches 0.40:** the two largest removers are named together and the trade-off clause decides between
   them; if neither moves with E65, the supply (margin + collision delivery per unit E55) is named.

**Arms each outcome names** (pass 163 builds and sweeps it):
- erosion → the erosion of high belts (orogenic erodibility, or erosion's access to base level: plateau interiors
  drain internally and erode slowly on Earth);
- flow → the measured rheology's strength in thick crust (`crust_flow` 'rey');
- foundering → partial or delayed densification and the foundering kinetics (G1's suggestion);
- transfer → its dissection (defect work);
- supply → the collision delivery (kernel spread, convergence).

Reported, not deciding: area of crust ≥ 55 / 65 / 70 km, belt counts and lifetimes, the hidden pool, belt heights.
Earth context only (not used to decide): denudation of plateau interiors is of order ten metres per Myr against
millimetres per year on steep orogenic fronts.
