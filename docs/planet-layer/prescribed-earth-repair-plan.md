# Why the three prescribed Earth problems survived pass 207

**14 December 2026 · Research plan.** The [regional diagnoses](prescribed-earth-diagnoses.md)
describe what happened. The [replay queue](follow-up-207.md) gives the next
experiments. This note explains which model changes those experiments could
justify. Pass 206 remains the reference. No proposed change below is adopted.

## Why the fixes fell short

I repeatedly found a measurable error and tested whether correcting it would
repair the landscape. In Australia a better crustal thickness estimate left
more land underwater. In the Himalayas better velocities left two of three
mountain profiles lower. In Europe suppressing most of an early rise still
left open the question of why today's plain is so high.

**The missing step was to account for what survives.** Prescribed rotations
constrain plate motion. They leave considerable freedom in the initial rock
and sediment, the vertical force from the mantle, and the fate of rock when
plates collide. A short replay can identify what moved the surface at one
moment. We also need to follow the same material to the present and check
the intervening history against independent evidence.

| Where to focus | What a repair must explain |
| --- | --- |
| Historical initialization | How to match reconstructed terrain without permanently encoding a temporary mantle force in crustal thickness. This affects historical Earth starts. |
| Basin evolution and mantle support | Why broad lowlands rise, sink or fail to fill. Sediment, loading and mantle physics also affect generated worlds. |
| Continental collision | How much incoming rock builds a wide, persistent mountain belt and where the rest goes. Separate prescribed plate transfers from shared deformation and erosion. |

## European Plain — the strongest case for additional data

**Get a dated record of basin subsidence first.** We can already measure the
height error. We need to know when the underlying rock should have sunk,
how much sediment accumulated above it, and which parts of the plain share
that history.

### Separate the early rise from the persistent height

The sample follows places that are 0–200 m above sea level today in the
reference map, within 5–48° E and 46–57° N. Their ancient elevation is an
open question. All heights below are relative to the simulated sea.

- **240–210 Ma.** Mean height rose from 286 to 1,373 m. From the same
  checkpoint, holding the imposed background part of dynamic topography
  fixed geographically gave 492 m at 210 Ma. Carrying it with the dominant
  European plate gave 416 m. The first intervention prevented 881 m of
  the 1,087 m rise. Both tests ended at 210 Ma.
- **40 Ma to today.** In the ordinary run, mean crystalline thickness
  increased from 38.15 to 39.98 km while the surface fell from 918 to
  855 m. The modern reference averages 129 m. In a separate full run,
  letting the initial background fade without replacing it left Europe
  at [903 m](journal/269_2026-12-14_mantle-process.md#results-of-the-isolated-handover-and-response-check).
  Removing that later forcing alone leaves the present problem intact.

One possible source of persistence is the 250 Ma fit. If mantle support
depresses the surface, the fit can compensate by adding buoyant rock. When
the depression passes, that rock remains. Across [six starting fields](journal/268_2026-12-14_pass-207.md#what-the-initial-fit-fixes-into-the-columns),
each extra metre of initial support at the same European sites corresponded
to **7.04 m less inferred crystalline rock**. Ignoring the uncertain support
during the crust fit lowered modern Europe to 562 m, but [global starting
elevation error](journal/268_2026-12-14_pass-207.md#changing-the-initial-inference-only)
rose from 14 to 411 m RMS. This establishes a tradeoff. It does not tell
us how much of the modern 725 m excess came from the start.

### What the existing observations can tell us

| Present European lowland sample | Model | Reference | Mean absolute local error |
| --- | ---: | ---: | ---: |
| Surface to crust–mantle boundary, Grad | 41.55 km | 40.84 km | 4.43 km |
| Crystalline crust, CRUST1.0 | 40.25 km | 38.24 km | 5.85 km |
| Sedimentary cover, CRUST1.0 | 1.49 km | 2.49 km | 2.15 km |

The small mean difference in total thickness hides large local differences.
The layer estimates suggest too much crystalline rock and too little
sediment. These products differ in coverage and method. Compare them on a
common grid with consistent depth references before interpreting the
differences. A kilometre of thickness error does not translate directly into
a kilometre of elevation error.

### Outside evidence worth obtaining

1. **When did the basin sink?** Seek dated well sections and reconstructed
   subsidence curves across the Mid-Polish Trough and North German Basin,
   including the interval before 250 Ma. The [Polish Basin reconstruction
   by Stephenson and colleagues](https://repository.tno.nl/SingleDoc?docId=81045)
   suggests earlier tectonic activity may still have been affecting the
   basin at the start of the simulation. A [Northeast German Basin study
   using 75 deep wells](https://www.sciencedirect.com/science/article/pii/S0040195199001948)
   reports a slowing of subsidence in the northwest and repeated tectonic
   activity in the southeast. Keep those two histories separate.
   Compare movement of the rock beneath the sediments after accounting for compaction, sediment
   load, erosion, past water depth and sea level. Carry the uncertainties
   through the comparison.
2. **Which layers are missing or too thick?** Use the [GFZ 3D-CEBS model](https://datapub.gfz-potsdam.de/download/10.5880.GFZ.4.5.2020.006nuoriugr/2020-006_Anikiev-et-al_3D-CEBS-Data-Description.pdf#page=2)
   for the present geometry of dated layers within its Central European
   coverage. Check for salt movement where sediment thickness and basement
   motion diverge, as in the [Pomeranian seismic profiles](https://gq.pgi.gov.pl/article/view/7402).
3. **Does the result extend east?** Compare the eastern platform separately
   with [EUNAseis seismic layers and velocities](https://researchprofiles.ku.dk/en/publications/eunaseis-a-seismic-model-for-moho-and-crustal-structure-in-europe/).
   Keep nearby uplands as controls. Check for shared source data before
   treating agreement between compilations as independent confirmation.

These are leads for new comparisons. Keep modern local measurements out of
the 250 Ma fit. Use dated sections to test the simulated history and reserve
other sections for validation.

### How the evidence would choose a fix

Trace the same material through 250–210, 210–40 and 40–0 Ma. Split the
plain by geological province. Flag replacements so that a change of plate
ownership cannot masquerade as local thickening.

Start with a plot for each well group through the 240–210 Ma rise. Compare
reconstructed and simulated basement motion over the same dated intervals,
then plot sediment thickness and surface height separately. If the basement
sank while sediment filled the space, a flat surface could conceal substantial
motion. Test whether the model reproduces that sequence before attributing
the entire surface difference to mantle support.

| First discrepancy on matched profiles | Where to investigate |
| --- | --- |
| Implausible rock or cover already required at 250 Ma | Fit sediment, crystalline thickness, thermal state and uncertain mantle support together in `scripts/historical_start.py` and `scripts/earth_relief.py`. Test several plausible starts against the same initial relief. |
| Plausible start, then dated basin subsidence missing | Check inherited extension, subsequent cooling and subsidence in `crust.py` and `lithosphere.py`. If basement motion agrees but fill diverges, inspect deposition, compaction and loading in `surface.py` and `isostasy.py`. |
| Excess rock appears abruptly late | Trace incoming volume through `scripts/earth_forced.py` and `composition.py` before changing any basin physics. |
| Layer histories agree but elevation stays high | Check densities, thermal buoyancy, flexure and mantle support against neighbouring profiles. Reconsider the elevation calculation before changing crust again. |

## Australia and South America — follow the floor

In the last 30 Myr Australia and Paraná–Chaco lost **709 and 683 m**
relative to sea level. The sea rose just 17 m. Preventing the Australian
199 Ma grid transfer shock still left most of the lowland submerged.
Changing initial sediment [reduced Australian crustal thickness error](journal/268_2026-12-14_pass-207.md#full-history-from-the-relief-conditioned-sediment-start)
from 6.46 to 4.62 km while the submerged share rose from 93% to 97%.
In the Amazon, [six histories beginning at 90 Ma](journal/268_2026-12-14_pass-207.md#same-present-support-different-histories)
ended with the same imposed background map and **0.88–2.08 million km²**
underwater. The intervening history matters.

Keep the [planned Amazon 165–130 Ma and Australian 115–90 Ma replays](follow-up-207.md#prescribed-earth-first)
first in the queue. Vary only how the imposed background evolves and moves
relative to the plate. Keep slab and hot spot effects active. At each
step record bed height, solved sea level, sediment delivered and removed,
and the response to loading. Follow persistent differences through to today.
Count enclosed depressions too. A successful change restores broad areas
to 0–200 m above sea level without lifting neighbouring uplands excessively.

## Himalayas — follow the rock through collision

[Improving material velocities](journal/268_2026-12-14_pass-207.md#burial-and-motion-result-so-far)
reduced belt velocity error from 6.55 to 3.74 km/Myr. Two of three crests
fell and none reached 4 km at 1° resolution. Separately, a [129 Ma transfer](journal/268_2026-12-14_pass-207.md#other-endpoint-reads-and-numerical-controls)
produced a 73.56 km surface before erosion and 5.39 km afterwards. That
event shows how a finished map can hide a transfer error. Its contribution
to the modern mountain deficit remains unknown.

First verify convergence perpendicular to the contact and account for
every arriving column, including buried rock. Check for missing or duplicate
arrivals during plate retirement. Then measure how much shortening builds
thick crust, how much rock moves under the other plate, and how much
spreads sideways or erodes. Inspect `composition.py`, `crust.py`,
`crust_flow.py` and `surface.py` in that order. Compare ridge height, area
above 4 km and plateau width at 77°, 85° and 92° E on both the native and
1° grids. A few taller cells cannot establish recovery of the belt.

## Separate simulator question — physically driven mantle support

Holding a background field fixed helps attribute regional motion. Designing
a physical replacement is a [separate investigation](journal/269_2026-12-14_mantle-process.md).
Start at `sim.py::_feed_slab_record`. Over the last 100 steps the [modeled
slab input](journal/269_2026-12-14_mantle-process.md#ocean-material-actually-removed)
was 2.49 times the thermal mass anomaly carried by the ocean material
actually removed. Match trench length, plate pair, direction, timing and
buried material before inferring excessive subduction or rescaling the
response. Then test `mantle.py` and `mantle_flow.py` against independent
observations. Keep that work separate from the regional replay controls.

## Evidence and acceptance

Use `outputs/earth-start-206-arc/forced` and the verified pass 207
departures. The local [timeline](../../outputs/earth-windows-207/earth-comparison.html),
[regional maps](../../outputs/earth-windows-207/index.html) and
[thickness comparison](../../outputs/earth-windows-207/crust-control.csv)
are outside Git. European means come from `regions.csv` in
`floor-control-250`, `support-240-fixed`, `support-240-Europe`, `handover`
and `prior-inversion` under `outputs/earth-windows-207`. Simulator modules
above live in [planet_tectonics](../../packages/planet-tectonics/src/planet_tectonics/).

Reproduce the unchanged checkpoint first. Keep water volume fixed and solve
for sea level. Require repeatable gains across histories in the regional
maps, raw and marine readings, neighbouring terrain and material budgets.
Check free Earth Start before adopting a historical change. For shared
physics, also use the [normal development and confirmation checks](../../CLAUDE.md#how-the-work-is-judged).
One favourable prescribed Earth history cannot establish a general fix.
