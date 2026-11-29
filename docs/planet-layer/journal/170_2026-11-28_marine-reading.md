### The marine-water reading added to the geography review (28 Nov; the user's decision)

The third review (journal 168) found the one-cell holes to be closed pits counted as seas. Astra's reply (journal 169)
proposed reading coastline and distance against marine water at spill level, beside the raw reading. The user decided
"Yes, add it" (28 Nov). This changes how the target is read, which is the user's call (CLAUDE.md).

#### 1. What was built

- `planet_reviews.geography.marine_surface(z, g)` uses Astra's p12 definition. Water is what connects, at or below
  sea level, to the deep ocean (nodes below −1,500 m; with none, the largest water body). Every other node at or below
  sea level is filled by priority flood to its spill level and reads as land. Only nodes at or below sea level change.
  A filled node takes the spill level of its whole enclosing closed basin, which in a rimmed interior can stand above
  the land around the pit. A spill level marks where a basin would overflow, not that it holds a lake. Astra's name
  for the reading is "distance to marine water".
- `seed_read` returns `end_marine` and `window_marine` beside `end` and `window`. Earth gets `earth_marine` beside
  `earth`, both with the ice regions left out. The printout gives the raw table first and the marine-water table
  second, each with its paired differences and per-seed rows. The sweep's `geography` review runs it unchanged
  (`run_sweep.REVIEWS`), so every sweep from now on reports both.
- Tests (`test_geography.py`, 4 of 4): an inland pit in a rimmed interior reads at the rim's height; a node open to the
  deep sea stays water; the deep ocean and an ocean island are untouched; a surface with no water is unchanged; the
  JSON carries both readings. Full suite: 397 of 397 (§3).
- Past results keep their raw definition. When an earlier decision is revisited, both readings are recomputed on its
  saved snapshots (Astra's condition).

#### 2. Today's default on both readings (`sweep-20261128-125543/therm_read-nearest`, development seeds; window −40 … 0 Myr)

| measure | raw: planet / Earth | marine-water reading: planet / Earth |
|---|---:|---:|
| land, % of the globe | 27.8 / 28.1 | 28.3 / 28.4 |
| one-cell water holes | 245 / 13 | 1 / 0 |
| one-cell islands | 260 / 29 | 258 / 28 |
| land–water crossings per Mkm² | 39.8 / 19.1 | 33.2 / 17.9 |
| dry land (four-ring ball all land), % of land | 54.8 / 68.8 | 64.3 / 71.9 |
| low flat interior, % of land | 5.1 / 14.2 | 6.3 / 15.7 |
| land ≥ 300 km from water, % of land | 47.7 / 62.1 | 57.8 / 66.1 |
| low land among that far land, % | 6.1 / 19.4 | 14.0 / 22.5 |
| shore step, m | 239 / 132 | 245 / 142 |

At 0 Myr the marine-water figures match Astra's p12 (holes 0.2 / 0, low land among far land 13.3 / 22.5%).

Read under the marine-water convention:
- The hole excess is gone.
- Crossings fall a sixth but stay at 1.9× Earth's.
- The islands are untouched (9× Earth's).
- Low land far inland and the low flat interior remain the main shortfalls: 14.0 against 22.5%, and 6.3 against 15.7%.

The planet's pits are not shown to be Earth's kind of terrain. Astra's basin comparison (journal 169 §4) is still to
run, and the islands and crossings stay a coast question under either reading.

#### 3. Tests

Full suite with the change: **397 of 397 pass** (pytest-xdist, eight workers, 2:54). STATE's scorecard now shows both readings for the coast and distance
lines.
