### Adoption (28 Nov): `therm_read` 'nearest' becomes the default, on the basement check corrected to unbooked thinning

After pass 115 (journal 160) traced pass 114's failed basement veto to booked erosion, the user decided to adopt the arm
on the corrected veto ("Yes, adopt it", 28 Nov). Re-reading the same deterministic runs with a narrower veto bends the
rule that reading rules are fixed before the runs. The user made that call; this entry records it as such.

#### 1. The corrected veto

`precheck-p115-basement/ocean_thin_net.py` replaces pass 112's `ocean_thin.py` as the basement veto. Per seed, the
largest snapshot deficit below 7 km must be covered by the booked subaerial erosion of normal oceanic crust (the
unbooked part at most 1 km³), and the return's clamp must be 0. Both Thermal Read sweeps, both arms, every seed: pass
(`reviews/ocean_thin_net.txt`). On the arm's seed 2001 the deficit is 337.9 km³ against 485.2 km³ booked.

**Correction to journal 160 §2–3:** the return's booked thickness shortfall is not 0. The same km³ slip as in journal
159 hid it. Per run it is 5,867–61,981 km³ under the control and 7,159–77,828 km³ under the arm (seed 2001's 77,828 is the
largest; the control's largest is 61,981). That is a loss the return declined to take, so it keeps material and never
thins a node. It is about 5 × 10⁻⁵ of the returned loss, against pass 112's R3 band of 10⁻³. Unplaced gain and the clamp
are 0 on every run. The finding stands: the return never took oceanic crust below its floor.

#### 2. What changed

- PARAMS `therm_read` 'nearest' (default), with the reason in its comment; `crust_review.PREDATING` gains
  `'therm_read': 'remap'`, so older runs are read with the setting they ran with; `test_therm_read.py` pins the new
  default. Full suite with the new default: see §3.
- No terrain claim: pass 114's frozen prediction failed on two lines (crossings unchanged on 2001–2006; shore step
  −122 m, better instead of worse). The measures that got worse are the next problem: the land's middle stands high
  (median 536 m against Earth's 380), and low land among far land fell to 6.1% (Earth 19.4).
- The new references for borrowing are the arm folders `sweep-20261128-125543/therm_read-nearest` (development) and
  `sweep-20261128-134224/therm_read-nearest` (confirmation) (CLAUDE.md, project map).
- STATE's scorecard is re-read on the new default's development window.

#### 3. Tests

The full suite with `therm_read` 'nearest' as the default: **395 of 395 pass** (`precheck-p115-basement/
pytest_all_new_default.txt`). The sweep's arm ran with exactly today's PARAMS (its `params_effective` differs from them
only in `threads`), so a bare run of the new default is that arm.

#### 4. Docs and code changed

Code: PARAMS `therm_read` default, `crust_review.PREDATING`, `tests/test_therm_read.py`. Probe
`precheck-p115-basement/ocean_thin_net.py`. Docs: this entry, the README row, STATE (rewritten for the new default and
its scorecard), decisions (one row), the audit, the project map, CLAUDE.md (the borrowing references and the basement
check).
