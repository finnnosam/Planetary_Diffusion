# Pass 119 rule (written 28 Nov before any reading)

## Question

Pass 118 (journal 164) found no single process behind the low land's thin crust, so by its rule this pass reads the
other side: why land on normal crust (35-45 km crystalline) almost never stands low on the planet, when Earth's does
(pass 117: Earth's lowest tenth of land stands on 34.5 km mean crust, held low by thick lithosphere and a low
residual). Which column term keeps the planet's normal-crust land high above its sea?

## Measure (exact split)

Normal-crust land: land (planet: continental, above the run's sea; Earth: above 0 m, ice out) whose crystalline crust is
35-45 km (planet: crust_thickness_m; Earth: CRUST1.0 total minus sediment). Its low tail: the lowest quarter of that
land by elevation (area-weighted rank 0-25% within the class). The tail's mean height above sea splits exactly into
Airy crust, densification, sediment, lithosphere, rest (planet: dynamic field + flexure and water load; Earth: the
law's residual) and sea (planet: minus its sea on the datum; Earth: 0). Excess E_k = planet - Earth per term; X = sum
= the tail's height excess. Planet: window -40 ... 0 Myr (nine snapshots), today's default
(`sweep-20261128-125543/therm_read-nearest`), mean per seed, six development seeds, sem over seeds. Earth main
reading: all land, seismic L.

## Decision

1. A term with E_k >= 0.5 X and above 2 sem is named; it decides pass 120:
   - lithosphere: the support of normal-crust interiors (L against Earth's under its platforms);
   - rest: the dynamic field and flexure under continental interiors (the parked field thread);
   - sediment: the interior basins' fill;
   - Airy or densification: the crust within the class (its thickness spread or deep law);
   - sea: the sea's level against the continents (the ocean basin, open problem 4).
2. Else, two largest positive terms together >= 0.75 X, each above 2 sem: both named, the larger decides.
3. Else: not one term; pass 120 splits the subduction zone's rules on thin land (pass 118's lead).

Reported, not deciding: the class's quantiles above sea and its share below 200 m, planet against Earth; the class's
median by term; Earth on full-land 1-degree cells, on 33-47 km, and with class-age L (CRUST1.0's thickness errors blur
Earth's class, which a class conditioned on CRUST1.0 cannot avoid: if the alternatives flip the named term, the
reading is marked fragile and decision 3 applies).
