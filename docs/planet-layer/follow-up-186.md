# After pass 186 · Can plate history predict inland heating?

Resume with **pass 187**. No run is pending. This is a working plan. Record the question, comparisons
and decision criteria in a new journal entry before running probes. Leave the earlier lists intact.

## Why this is next

[Pass 186](journal/247_2026-12-12_pass-186.md) tested modern Earth at fixed water volume.
The usual arc belt reached only 2 of 23 western US highland cells. A mapped Laramide flat slab
reached 22. Resetting thermal age across that footprint at 48 Ma reduced mean absolute crust error
from 10.19 to 3.54 km in those cells and from 6.54 to 4.73 km across 427 western cells.
The advantage over a displaced footprint was smaller and sensitive to the spatial blocks used.

The footprint and its end date were supplied. The 48 Ma reset was a deliberately strong test of
the effect of heating. It establishes neither a physical removal date nor the depth of heating.
The simulator and Earth Start defaults remain unchanged. The long-term test is whether a world
can develop realistic crust and topography without being given its future geography.

## First check the reference

Use [the same reconstruction loader](../../scripts/historical_start.py) as passes 185–186.
The local Müller 2019 v2 combined topology already contains the Andean features. A metadata check
of `gpml:TopologicalSlabBoundary` gave the following ages at integer Ma, inclusive.

| Feature name in the source | Records | Integer ages in Ma |
|---|---:|---|
| Southern Andes Flat Slab Section | 11 | 11–0 |
| Central Andes Flat Slab | 18 | 41–27 and 17–12 |
| Northern Andes Flat Slab | 9 | 9–0 |
| Colombian flat slab | 9 | 9–0 |
| Columbian flat slab | 1 | None. Valid from 3.9 to 3.1 Ma |
| Laramide flat slab | 1 | 100–49 |

These are feature validity dates. Resolved coverage and the continuity of the individual slabs
still need checking. Inspect both spellings of Colombian. Many short records describe successive
stages. Track coverage on moving material across records, including **0 Ma**. Distinguish an active
slab, a confirmed exit and a gap in the reconstruction. A record ending alone cannot establish
withdrawal. In particular, investigate the central gap before assigning any thermal event there.

## Suggested sequence

1. Resolve the outlines as reference data. Map where and when they cover the same continental
   columns as pass 185. Check whether the histories used for prediction already depend on those
   outlines or their rotations. Document any overlap before calling the comparison independent.
2. Predict the inland extent and retreat from plate and slab history. Keep the target outlines
   out of the predictor. Score spatial coverage and timing separately, including missed and
   spurious events. Compare to the narrow arc and a displaced control. Keep a second margin
   for testing before adjusting any model choice.
3. If the geometry carries useful information, test the thermal response separately. Compare
   active and withdrawn segments, stable lowlands and highlands. Reuse the matched crust,
   thermal maps and heat-flow checks. Keep the supplied-outline experiment as a diagnostic.
   A modern static fit alone cannot establish improvement over 250 Myr of motion.

## Where to resume

| Reference | Local files under the project root |
|---|---|
| [Modern inversion and seismic masks](journal/245_2026-12-12_pass-184.md) | `outputs/earth-modern-184/` |
| [Continental paths, strain and thermal controls](journal/246_2026-12-12_pass-185.md) | `outputs/earth-history-185/history-*.npz` and `thermal.npz` |
| [Arc and slab tests](journal/247_2026-12-12_pass-186.md) | `outputs/earth-arcs-186/western.png`, `events.npz`, `slab-scores.json` |

The outputs are local and ignored by Git. The [pass 186 scripts](../../outputs/planet-calibration/precheck-p186-arcs/)
are tracked. Start with `slab.py` for the trajectory checks and `assess.py` for the comparisons.
The Laramide script assumes a single named polygon, a western US mask and one episode.
The Andean records require different handling. Give new experiments their own output directory.
