# After pass 207

Start with the [regional handoff](prescribed-earth-diagnoses.md) and
[verified events](journal/268_2026-12-14_pass-207.md).
The reference remains pass 206. Work at n = 217 with two Numba threads.
Keep the original water inventory. Let the solver find sea level.
Judge lowlands on actual elevation, including closed depressions. Keep
the earlier [pass 206](follow-up-206.md), [205](follow-up-205.md)
and [204](follow-up-204.md) lists open.

## Prescribed Earth first

1. **Split the main Amazon and Australian falls.** The biggest Amazon
   increase in mean depth over 30 Myr is 164 → 134 Ma. Replay 165 → 130
   with the unplaced support held geographically, then carried by 701
   through 145 Ma and 201 thereafter. Focus on 163 → 162 and 152 → 142.
   Do the analogous 115 → 90 comparison for Australia with 801. These
   are attribution controls. Preserve the normal slab, hot spot and
   sediment processes. See the [predictions and windows](journal/268_2026-12-14_pass-207.md#early-south-america-and-the-later-australian-fall).
   Save one height per tracked site at each step alongside the verified
   hashes for the compact maps. The existing control already contains
   annual regional totals. Do not rebuild the original cache.
2. **Separate initial sediment from real subsidence.** The same relief
   at 250 Ma can imply very different rock thicknesses. Compare
   `prior-top` with `assumed.py independent` on the unchanged prescribed
   stages only to isolate the source of the thickness difference.
   The latter was prepared but has no forward trajectory. Both
   [failed the modern check](journal/268_2026-12-14_pass-207.md#modern-check-of-the-sediment-assumptions)
   on all six extra rank draws. Keep the ordinary inversion.
   Test the original, relief-conditioned and independent alternatives
   on the same material, using the displacement, erosion, burial and
   sediment ledger. Compare repeated draws and the independent Moho
   readings before treating any starting assumption as an improvement.
   Do not supply modern local sediment or crust to the historical run.
3. **Check the erosion result across histories.** Reuse
   `redraw-90-1` through `redraw-90-6` as the controls. Repeat with
   four coupled bed and sea updates per step, preserving the ordinary
   water law. Use the [registered criteria](journal/268_2026-12-14_pass-207.md#six-paired-trials-of-continuous-water-loading).
   Track where sediment settles when the bed approaches sea level and
   the area, depth and duration of genuine emergence. A better numerical
   solve can leave more lowland submerged. Reuse the six
   [histories with the same final support](journal/268_2026-12-14_pass-207.md#same-present-support-different-histories)
   in `bridge-90-*` to trace why the Amazon still varies by
   1.20 Mkm² in submerged area. Separate the effects of cover,
   crystalline thickness, host changes and slab response at the
   same addresses. Keep all six histories in the comparison.
4. **Keep the birth and retirement tests distinct.** The parent frame
   prevents the Australian 199 Ma transfer shock, but the six starts
   do not pass all height and motion checks. Investigate why ordinary
   draw 1 and retained draw 6 exceed the peak gate at opposite settings.
   Include the 11,222 m peak at 78 Ma in `prior-cover`. Locate the
   highest finished cell separately from the pre-erosion peak.
   On the Himalayan transfers, test the no-missing and no-conflict
   identities before extending any forward assignment. Check actual
   occupied and hidden arrivals together, including later re-exposure.
   Trace the remaining thickest columns at 78–72 Ma before revising
   the distribution rule. See the saved receiver at grid 13, site
   211666. Use the European Plain and its neighbours as controls.
5. **Complete the map checks.** Read the stored one-degree
   `atlas.npz` histories against PALEOMAP after handover. Keep the
   two surface readings and independent native profiles. Evaluate
   where changing host identity makes a control position a poor
   proxy for the same material. An atlas of the before- and
   after-erosion Himalayan events can use the existing `retire-*/local-*.npz`.

## General numerical correction

The experimental `collision_lithosphere=material` synchronizes the
thermal response with arriving rock. This issue also occurs in generated
worlds. The default remains `thicken`. Do not infer a lowland fix from
the one-step identities.

- Seed 1058 is already used for the separate precheck. Next unused is
  **1059**. Never pool the precheck with the six development worlds.
- [The 1058 pair](journal/268_2026-12-14_pass-207.md#collision-precheck-on-seed-1058)
  passed the integrity checks. Low flat interior fell 9.97 → 5.32%
  raw and 11.85 → 6.33% marine in the last 40 Myr. Keep the
  [original criteria](journal/268_2026-12-14_pass-207.md#a-generality-check-for-collision-timing).
  For the development comparison run `Collision Material Sweep.cmd`
  without arguments, then with `probes SWEEP_DIR` on the printed path.
  This six-world comparison was **not started** in pass 207.
- Verify the pass 206 borrowing identity and all normal vetoes. Compare
  raw and marine window and endpoint geography, the continental datum,
  and the [completed free Earth comparison](journal/268_2026-12-14_pass-207.md#free-earth-start-and-final-status)
  and prescribed readings. Free Earth also lost lowlands. Use the existing forecast
  and integrity criteria. No claim of terrain improvement, no use of
  confirmation seeds. If accepted later, preserve older checkpoint
  behaviour, update the parameter audit and verify the preview cache.

## Other accounting issues

- The [102 Ma hot spot](journal/268_2026-12-14_pass-207.md#capacity-and-first-plume-results)
  misses 0.307 Myr of steady eruption, about 3,050 km³. Test integration
  through the last partial step across sources and step sizes. Keep
  the end of vertical support separate. Recovering that volume alone
  changed mean Amazon elevation by only 0.002 m.
- Check the [602 → 380 ocean merger](journal/268_2026-12-14_pass-207.md#two-retirements-at-200-ma)
  independently of the Australian grid transfer. Separate true
  consumption of oceanic crust from lost readers. Do not carry an
  artificial ocean remnant as a fix for a continental problem.

## Separate simulator question

The [mantle-process study](journal/269_2026-12-14_mantle-process.md)
has its own inputs and acceptance criteria. Keep it separate from the
regional fixes above.

- The fixed response failed the history power bound. Do not tune the gain.
  Over the last 100 steps the live input is 4.10 times E3 and
  [2.49 times the thermal anomaly of removed ocean material](journal/269_2026-12-14_mantle-process.md#ocean-material-actually-removed).
  Pair the departure in `supply-250/` with the arrival one step
  later in `removed-250/` under `outputs/earth-mantle-207/`.
  Resolve the excess counted trench length and distinguish disappearing
  ocean floor from physically justified subduction. Use the saved
  removal records and the existing E3 example. Match the actual
  downgoing and overriding plates and audit unlocated mass before
  comparing mantle responses.
- The inherited-slab experiment has verified starting columns. Compare
  removing the imposed background before cover assignment, after cover
  assignment and restoring only future support on the same start.
  Verify the initial hash, loading history, slab scaling and heat
  sources. The complete matched histories and separate visual comparison
  remain open. No production setting was changed.
