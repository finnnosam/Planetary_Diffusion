# Pass 115: where new oceanic crust goes below 7 km (rule written 28 Nov before any replay)

Permission: the user allowed an integrity-only replay of confirmation seed 2001 (28 Nov, in chat, after pass 114: "Yes,
replay 2001"). The replay reads no terrain measure of 2001: no geography, hypsometry, land, level or anything a
prediction line uses. It reads only oceanic crust thickness, the sub-step that changes it, and the identity of the
replay against the sweep's snapshots.

Question: under the pass 114 arm (`therm_read` 'nearest'), which sub-step of `step()` first makes a live oceanic plate
node, or an oceanic world node, thinner than 6,999 m on seed 2001, and by which branch of the code?

Replay (`replay.py`): `PlateSim(CubeSphere(217), seed=2001, t0=-250, params={'therm_read': 'nearest', 'threads': 2})`,
NUMBA_NUM_THREADS=2, `state()` after every step as `simulate_plates` records. Steps to -95 Myr.

Checks, each step: (a) the oceanic world nodes below 6,999 m at the entry of `_update_rasters` (the world as the step
leaves it, with `new_crust` and the crust type); (b) the live oceanic plate nodes below 6,999 m before and after each of
`_update_rasters`, `_backarc_strips`, `_separate_pieces`, `_merge_events`, `_split_events`; the method after which a
node first appears thin is named. Inside `_update_rasters`, every `_tent_return` call's result on oceanic nodes and the
nodes switched on (`new`) are checked.

Validity: the replay equals the sweep's saved snapshot (every field) at each saved epoch from -240 to -100 Myr. If it
differs, nothing is read and the difference is found first.

Reading: the first sub-step that makes thin oceanic crust, its branch, and the count and size by step to -95 Myr. The
fix is designed on what is found, built with a unit test of that case, and checked on development seeds (the default
path identical where the fix does not touch it). After the fix, the pass 114 arm is rerun against C on both seed sets
with the frozen `precheck-p114-therm/prediction.md`.
