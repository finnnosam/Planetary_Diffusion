# First read, 28 Nov 2026 (before STATE, decisions or the journal)

Read: the tectonics code (params, sim, isostasy, surface, lithosphere, deep_crust, parts of composition), today's
default `sweep-20261128-125543/therm_read-nearest` (seeds 1001-1006, 0 Myr and the -40 ... 0 window), its reviews,
and the Earth references. Probes p1-p11 in this folder (each prints its own output to a .txt beside it).

What looks right: land share (27.5% against 28.1%), the land's overall percentiles (252 / 435 / 820 m against
206 / 412 / 861), the shelf share of the sea, the large-scale shoreline (after one majority pass the coast is
16.5-21 crossings per Mkm^2 against Earth's 15.2; after three, 13-17 against 13.8).

## Largest failures, ranked by how much of the map they touch

1. **The interior stands too high, and its lowlands are missing** (land 400+ km from water, about 40% of the land).
   Median height at 400-800 km from water 830 m against Earth's 415; beyond 800 km 1,040 against 518; land below 200 m
   among land 300+ km from water 6% against 19%. Too much land between 1 and 2 km (26% of land above 1 km against
   20%). The overall hypsometry matches only because the planet has more coast and less interior (p1, p2).
   Suspected cause: the column law. At the same crystalline thickness the planet's interior stands 230-460 m above
   Earth's from 30 to 50 km (p11: Earth's interior is flat in crust, 389 m at 30-35 km to 457 m at 40-45; the
   planet's 639 to 918). Applied to Earth's own columns (CRUST1.0 crust and sediment, Hoggard's L, no dynamic
   topography), the model's law puts Earth's 40-45 km crust 410 m too high at the median and Earth's interior
   300-450 m too high (p5): the law's slope is pure Airy (142 m per km of crust) while Earth's elevation rises about
   45 m per km through 30-45 km. Second: the planet's continents sit on positive dynamic topography (+120 to +240 m
   in the interior, p2), as the cluster stays over the slab-free upwelling. Third, minor: interior sediment is thinner
   than Earth's (0.5-0.9 km bulk against 1.3), i.e. no interior sag basins.

2. **Grid-scale shoreline noise** (every coast; about a third of the land lies within 150 km of water).
   One-cell holes 18x Earth's, islands 10x, crossings 2x; removing one-cell features and smoothing once brings the
   coast to Earth's (p7) and closes half the interior-distance gap (far300 47 -> 55% against Earth's 62 -> 65%, p8).
   The holes are shallow (-17 m median) continental sediment pits on low land, ~200 m short of their neighbours'
   sediment, never at boundaries, new every snapshot (p6). A replay (p9b, p9c, p9d) shows the low land flickering every
   step: on continental nodes within 200 m of sea level the erosion changes the height by a median 34 m (p90 170 m)
   per 1 Myr step with a grid-scale alternating pattern (lag-one correlation with the neighbours' mean -0.16), the
   round trip to the plate rasters changes it back by as much (correlation -0.35 with the erosion's change), and 17%
   of those nodes cross sea level in each half step. Suspect: the erosion and deposition kernel on low-gradient land
   at 46 km (the loose cover entrained without a threshold), fought by the overlap remap's averaging; not the remap
   alone.

3. **High mountains and plateaus missing** (about 0.5% of the surface, but the most visible relief).
   Land above 4 km 0.2% against 1.9%; above 3 km 1.6 against 3.0; land p99 3.2 km against 4.7; crust of 55-80 km
   stands 2.7 km against Earth's 4.4 (p3, p10). Suspect: three sinks stacked on thick crust: the pressure
   densification (-790 to -1,200 m on 55-90 km crust; on Earth's own Tibet and Andes columns it predicts 2.7 km
   against 4.4 observed, p5), collision-thickened lithosphere, and eclogite foundering at 65 km. Earth's thickest crust
   stands at its plain Airy height.

4. **Drowned continental band too wide, shelves too narrow** (3-4% of the surface).
   -1,000 ... -200 m holds 7.7% of the surface against 4.3%; 0 ... -200 m 2.9% against 5.0%; continental crust under
   water 36% against ~29%.

5. **The plate system is fragmented and the continents slow** (layout; its effect on the target measures is modest
   given probe 7).
   30-37 plates of at least 1 Mkm^2 (Earth 20); 14-25 mostly continental plates moving 1.2-2.2 cm/yr (Earth's 2.5),
   oceanic plates 6-8.7 (Earth 5.0); node-counted ridge and trench 175k / 143k km (seed 1001). The continents end as a
   cluster cut by narrow young seaways (maps.png), land within 300 km of water holds 25% of the ocean against 19%.

## What I would do first
Measure the column law on Earth properly (ETOPO against the law's prediction on CRUST1.0 + Hoggard columns, with
Earth's own flow-predicted dynamic topography taken out) and see whether one Earth-measured continental term (as
`ocean_depth_rule 'earth'` did for the floor) removes items 1 and 3 together. In parallel, trace the low-land
flicker to its kernel (erosion substeps, the cover law at theta 0, the deposition) with a short replay; it is a
numerics defect and needs no confirmation seeds.

## Addendum (same day, still before reading any notes)
Two corrections to item 2 from later replays. (a) The round-trip numbers in p9c and p9e are confounded: a fixed world
node sees the plates' relief advected under it (1-8 cm/yr is 0.2-1.7 cells per step), so "the round trip undoes the
erosion" is not shown by them. (b) The decisive test is p9f: after 40 steps, with every plate frozen (the composition
is then the identity), the erosion's churn on low land stays at a median 24-28 m per step with the same alternating
pattern, and the one-cell holes fall only from ~95 to ~55 in 20 steps (moving plates: ~90 throughout). So the
erosion and deposition kernel at 46 km makes most of the low-land roughness and the holes on its own; plate motion
adds roughly the remaining 40%. The erosion substep does not matter (p9d: 4 and 16 substeps give the same churn). Note
the erosion treats inland pits below sea level as lakes (connected_ocean is seeded only at z < -1,500 m), while the
geography measures count every node below sea level as water.
