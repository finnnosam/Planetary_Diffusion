# New chat handoff · Deep mantle gravity · 18 December 2026

**Continue with pass 270. First audit whether the cold and warm anomalies below 1,700 km could physically fit in the available mantle volume.** Use both saved 500 Myr Earth histories before launching new runs. The gravity problem is still open.

Read [working instructions](../WORKING.md), [Right now](STATE.md#right-now--historical-geoid-and-polar-wander-data) and [pass 269](journal/332_2026-12-18_pass-269.md). The last code commit was `bb0046f`. No sweep is active. Keep the shared solver accuracy fix and the separation of trench geometry from age-supported thermal input. Production still defaults to kinematic transport. The experiments use coupled midpoint Stokes transport, an open 660 km boundary and 15 TW net core heat.

## What changed the diagnosis

The simulated east–west density contrast weakens at 1,700–2,500 km and reverses below 2,500 km. Both seismic conversions show it strengthening. Compression worsened both gravity fits. Even the best tested mixtures of current and earlier slab locations at fixed depth and mass fell short. [Comparison chart](../../outputs/earth-density-269/depth.png)

After pass 269 we repeated a diagnostic on the coupled controls. We replaced present-day density coefficients at degrees 2–8 with Smean2 or S40RTS estimates and rescored gravity. Ranges span those two conversions.

| Depth replaced | Local losses, Chambat fit | Reconstructed trenches, Chambat fit |
|---|---:|---:|
| None | 0.239 | 0.311 |
| 2,500–2,891 km | 0.329–0.353 | 0.366–0.387 |
| 1,700–2,500 km | 0.476–0.485 | 0.503–0.507 |
| 1,700–2,891 km | 0.531–0.534 | 0.527–0.529 |

Only the last row cleared both gravity reductions, both relief checks and deep flow direction in all four comparisons. **Prioritize 1,700–2,500 km even though the sign reversal is deeper.** The substitution isolates the error. Keep seismic fields out of the simulation. This follow-up was run interactively. To reproduce it, use `Study().obs` and `Study().score` from [base269.py](../../outputs/planet-calibration/precheck-p269-density/base269.py) on copies of `x[0]`, masking shell centres by depth and `2 <= D <= 8` elementwise.

## First investigation

1. Load [coupled archives](../../outputs/earth-forcing-268/coupled/) with `file(code, 'coupled')` and `supply(code, 500)` for `local` and `earth`. The histories share their first 250 Myr. Use [areas](../../outputs/planet-calibration/precheck-p267-displacement/area267.py) and surviving parcel IDs to estimate rock volume independently of thermal weights. **Thermal mass excess is not total rock mass.** Check the assumptions about thickness, compression and temperature contrast.
2. Compare implied occupied volume with available shell volume at several spatial resolutions. Separate cold, warm and background material, trace persistent concentrations by age and plate, and check heat and parent balances. Pass 267 already tested displacement at release. This audit concerns later accumulation. Compare against Earth at the same time, plate and place. Historical geoids are model estimates.
3. If the audit finds a violation, fix its source and rerun both histories. Otherwise test a conserved, initially uniform basal composition layer and a mature initial circulation separately. Let geography emerge. Check sensitivity to the seismic density conversion. [Thermochemical modelling precedent](https://academic.oup.com/gji/article/238/3/1651/7701802)

## Acceptance criteria

Target at least 0.50 variance reduction against **both** EGM2008 reductions at degrees 2–8, 150–300 m RMS relief for degrees 1–3 and 1–31, and equatorward flow at 2,700 km. Check both seismic conversions at matched depths. Keep water and output contracts fixed. Generalize changes to generated planets and smoke-test development seeds 1001–1006. Lowland tuning is outside this pass. Commit locally and leave pushing to the user. This handoff is a one-time request.
