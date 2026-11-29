# Pass 121 rule (written 28 Nov before the measurement; seed 1001's whole-run trench totals in stats.json were seen
# while locating the fields, nothing else)

## Question

Pass 120 (journal 166) named back-arc extension and forearc subduction erosion as the subduction zone's thinning of the
low land. Are their rates outside Earth's range on a common footing, and if so, is the rule's value or something
upstream (how much ocean the margins consume) the cause?

## Measures (today's default, development seeds 1001-1006; per seed, then six-seed mean and sd)

- L: the continental overriding trench length, km (the model's own record `overriding_cont_trench_m`, summed over
  steps, divided by the steps), whole run and window -40 ... 0 Myr; beside it all overriding trench.
- F1, forearc erosion per km of continental overriding trench, km³ per km per Myr: pass 120's whole-run rate on
  continental crust over the whole-run L. Earth: 25-50 (von Huene & Scholl 1991; the audit's source for H).
- A1, arc addition per km likewise, against Earth's ~40 (Scholl & von Huene 2009 ~1.0 km³/yr over ~25,000 km; the
  audit's source for arc_H_cont_m).
- C: ocean consumed per km of all overriding trench, km² per km per Myr (= mm/yr): the routed consumed area
  (`trench_flux_routed_m2`) over the whole run's overriding length. Earth: its ocean-floor production 3.37 km²/yr
  (STATE scorecard) over Bird 2003's subduction length (PB2002 SUB steps, summed here).
- B1, back-arc: the share of continental overriding trench extending faster than 5 mm/yr (window), against Earth's
  continental upper plates 0.11 (Lallemand et al. 2008 Table 1); beside it shortening > 5 mm/yr (Earth 0.21).
- B2, the thin-crust profile: share of continental crust (crust + sediment >= 20 km) that is 20-30 km thick, within
  200-1,500 km of a subduction boundary, against the same share beyond 1,500 km (the excess), planet window against
  Earth (CRUST1.0, Bird 2003 SUB steps; pass 92's `thin_by_trench.py`: band shares 0.35-0.14, beyond 0.070).

## Decision

1. Forearc erosion: F1 inside 25-50 -> its value stands, no arm. F1 above 50: if C (planet / Earth) is at least
   F1 / 50, the excess is the consumption (how much ocean the margins take: STATE open problem 4) -> pass 122 takes the
   ocean's consumption budget, no H arm; else an H arm from Earth's per-km rate at Earth's convergence.
2. Back-arc: B1 above 0.22 (twice Earth's) and the planet's excess thin share in the 200-1,500 km band above 1.5x
   Earth's -> the back-arc is too strong; since its rollback laws are already swept (pass 93), pass 122 reads the upper
   plate's trenchward speed against Earth's (Lallemand 2008) before any arm. Else its rate stands.
3. If neither names an arm, the independent review runs next (STATE: four passes without progress on the target).
