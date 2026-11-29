# Pass 120 rule (written 28 Nov before any run or reading)

## Question

Pass 118 (journal 164) found the subduction zone's changes the largest single term of the land's middle-minus-low
crust contrast (2.08 km of 5.59, 37%) and of thin land's deficit (-7.3 km on land < 30 km). Pass 119's rule (decision
3) sends this pass to split that term by rule. Which of the subduction zone's rules thins the low land's crust?

## Method

Pass 118's observed replay (`precheck-p118-crust/crust_budget.py`), copied with the subduction component split into
the rules of `_subduction_thickening` (each passed through the return on its own, as the other components):
arc addition on continental crust (the trench flux's continental term), arc addition on oceanic crust, forearc
subduction erosion (the flux's negative term), the per-step floor clamp (30% of a continental column; the oceanic
basement), docked arc crust spread on oceanic plates, margin shortening's moved crust, and back-arc extension. The
per-term fluxes come from calling `trench_flux_consumed` with each term alone (the flux is a sum over terms); the clamp
is the step's subduction total minus the other parts. Development seeds 1001-1006, 250 Myr, same window reads.

Integrity: each replay identical to the sweep (29 saved epochs); the parts sum to the subduction total every step
(≤ 1e-6 m); the subduction term's contrast equals pass 118's within 0.01 km on every seed (the same trajectories).

## Decision

S = the subduction term's middle-minus-low contrast (km, six-seed mean of window means); S_r per rule (sum to S).

1. A rule with S_r >= 0.5 S and above 2 sem is named; pass 121 measures that rule's rate and placement against Earth's
   measurement (forearc erosion: Earth's subduction erosion, ~1-2 km³/yr, von Huene & Scholl 1991, Clift & Vannucchi
   2004; back-arc extension: Earth's back-arc basins; margin shortening: where its moved crust comes from; the clamp: a
   numerics review of the cap) and builds the arm if the model's rate is outside Earth's range.
2. Else, the two largest positive rules together >= 0.75 S, each above 2 sem: both named, the larger first.
3. Else: no rule carries it; pass 121 is the independent review (four passes without progress on the target).

Reported, not deciding: the same split on thin (< 30 km) against normal (35-45 km) land; each rule's global volume
rate on continental crust over the run (km³/yr) beside Earth's figures.
