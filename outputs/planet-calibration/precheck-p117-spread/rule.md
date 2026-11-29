# Pass 117 rule (written 28 Nov before any reading)

## Question

Under today's default (`sweep-20261128-125543/therm_read-nearest`, development seeds 1001-1006), the land's middle
stands too high above its low side: land median above sea 536 m against Earth's 380, and low land among far land 6.1%
against 19.4%. Which column term of the model's elevation law carries the excess of the land's middle over its low
side, against Earth's column on the same law?

## Measure (exact split)

Land: planet nodes above the run's sea and continental; Earth nodes above 0 m, ice regions out. Slices by the land's
own area-weighted elevation rank: low p05-15, middle p45-55, high p85-95. For each term the area mean in each slice.
The contrast of a term is its middle mean minus its low mean; the terms' contrasts sum exactly to the elevation's
contrast (the sea cancels inside one run).

Terms (`precheck-p82-stepback/common.py`): Airy of the crystalline crust, densification, sediment column, lithosphere
term, and the rest. The planet's rest is its dynamic topography plus flexure and water load; Earth's rest is ETOPO minus
the law on CRUST1.0 / GlobSed-free inputs (its residual, which holds Earth's dynamic topography, flexure and the law's
errors). Earth main reading: all land, ice out, lithosphere term from seismic L (Hoggard 2020); beside it, class-age L
and full-land 1-degree cells (robustness, not deciding).

Planet: per seed the mean over the window's snapshots (-40 ... 0 Myr, every 5 Myr, nine); six seeds give mean and sem
(sd / sqrt 6). Excess of term k: E_k = planet contrast_k - Earth contrast_k; X = sum of E_k = the elevation contrast's
excess.

## Decision

1. If one term has E_k >= 0.5 X and E_k > 2 sem, it is named; it decides pass 118's work:
   - Airy: the land's crust-thickness spread by rank, traced by process (collision thickening, crust flow, stretching).
   - sediment: where the sediment lies by rank (the lows' fill), traced by process (deposition, erosion, export).
   - lithosphere: L by rank, traced by process (resets, thickening, cooling).
   - densification: the deep crust's law by rank.
   - rest: the planet's dynamic field and flexure on land against Earth's residual (the field thread unparked).
2. Else, if the two largest positive terms together reach >= 0.75 X and each is > 2 sem, both are named, and pass 118
   traces the larger first.
3. Else: the excess is not one or two terms; reported as such, and pass 118 reads the far-land low side directly
   (where the low land among far land goes) instead of the column.

Reported, not deciding: the high slice's contrast over the middle; the same split for far land only (>= 300 km from
water); the paired change control C (`therm_read-remap`) -> default by term (which term moved the contrast in pass
114); Earth's alternatives. The window's snapshots are not pooled as independent samples; the seed is the unit.
