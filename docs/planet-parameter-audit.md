# Planet layer: parameter audit (23 Oct 2026; updated after the margin sweep)

Every tunable value in the planet chain, labelled by where it comes from, so that values fitted to the planet's own
output can be replaced by Earth measurements or by mechanism (the user's direction of 23 Oct: realism; no value
that exists only to make a band pass).

Kinds:
- **M**: measured on Earth (a value or range from data; source given).
- **P**: physics, a conservation law or a mechanism with no free value.
- **A**: assumed: plausible, not fitted, but without a source. To be sourced or checked.
- **F**: fitted: chosen because the planet's output then passed a band, or picked from a range by a sweep score.
  To be replaced.
- **N**: numerical (resolution, stability, step size).

Files: `packages/planet-tectonics/src/planet_tectonics/params.py` (PARAMS), `.../planet_tectonics/mantle.py` (PARAMS),
`packages/planet-landscape/src/planet_landscape/landscape_evolution.py` (DEFAULTS, used by the graph kernels at both
grids), `.../planet_landscape/coupling.py`, `scripts/run_planet_landscape.py`.

**29 Oct 2026: the working baseline is now PARAMS.** The Earth-calibrated 46 km erosion law (`erosion_K_factor` 1.0,
`erosion_theta` 200, `erosion_Sc` 0.036) and Earth's margin budget (`margin_shortening` True, `sediment_accretion`
0.13), which every sweep passed explicitly from 23 Oct, are the defaults. Rows below that call 0.75 / 6 / 0.05 /
False / 0.75 the default describe the state before that.

## 1. Fitted values (F): the replacement list

| Parameter | Value | How it was set | Earth reference / replacement |
|---|---|---|---|
| `sediment_accretion` | 0.75 | matched Earth's *absolute* sediment subduction (1.65 km³/yr) while the deep-sea sink deleted half the export (18 Oct) | **M available, conflicts:** 0.13 length-weighted (von Huene & Scholl 1991). In the running margin sweep |
| `subduction_H_cont_m` | 2,500 m | sweep-20261018-144253 (ranges for the arrangement score) | **conflicts:** adds 5–8 km³/yr of new crust vs Earth's ~1.0 at continental margins. Replaced by `margin_shortening` (shortening rate from Oncken 2006 + arc addition 750 m). In the running sweep |
| `breakup_thick_m` | 17,500 m | shelf gate, sweep-20261022-194148 (bracketed 12.5–20 km, picked by the bands) | **conflicts:** hyper-extended margins break up at ~5–15 km of crust. Tested 23 Oct at Earth's middle values (10 km, `rift_width_km` 100): Earth's thin-crust share and median thickness (CRUST1.0), but 48% continental area and +23% volume (seventeenth pass) |
| `erosion_K_factor` (46 km) | 0.75 | sweep-20261018-164500 score | **tested 23 Oct against OCTOPUS ¹⁰Be rates (fifteenth pass): the current law is ×8 too fast; Earth-calibrated pooled fits: (K × 1.0, θ 200) or (K × 0.1, θ 100), Kd × 4, Sc 0.036. In `Earth Erosion Law Sweep.cmd`** |
| `erosion_theta` (46 km) | 6 | shelf gate (sweep-20261022-194148); was 8 from step 6 | **Earth data: 100–200** (fifteenth pass). 15 Nov (pass 85): a bedrock threshold, applied to loose sediment too; since pass 86 (`sediment_entrainment` 'cover', section 3) it holds on bedrock only |
| `erosion_Kd_factor` | 4 | calibrated against the 11.53 km model (step 6), i.e. against the model, not Earth | same steady-state test |
| Retired random dynamic topography | Removed in pass 209 | Historical sweeps and journal 80 | The measured spectrum still supplies targets for slab flow below. |
| `shelf_kappa_m2_yr` | 3·10⁴ | shelf gate (from 0, 3·10⁴, 10⁵) | stratigraphic-model values (Kaufman 1991, Rivenæs 1992, Granjeon & Joseph 1999) as published, or shelf-profile data (topset gradient ~1–2 m/km) |
| `cliff_retreat_m_yr` | 0.003 | shelf gate (from 0.003, 0.01) | measured cliff retreat rates by rock type (Earth: mm/yr to dm/yr) |
| landscape `THETA` (11.53 km) | 5 | 3-seed rule on denudation and 23 km texture of the planet's output | **tested against OCTOPUS (fifteenth pass): the law is ×12.5 too fast and its form does not match Earth's rate–slope relation at 11.5 km; needs a mechanism change (n > 1 or a sub-cell channel–hillslope split)** |
| coupling `smooth_km` | 80 km | removes beaded collision belts (one-node pulses at 46 km) | a belt shape from mechanism (collision width from convergence and crust strength); for now a numerical fix, kind N/F |

## 2. Assumed values (A): to source or check

| Parameter | Value | Note / Earth data to check against |
|---|---|---|
| plate speeds: `v_min_cm_yr` 1.5, `v_slab_cm_yr` 9, `slab_ref_km` 6000, `v_ridge_cm_yr` 1.5, `ridge_ref_km` 8000, `ridge_torque` 0.3, `cont_drag` 0.3, `collision_ref_km` 1500, `tau_speed_myr` 10, `tau_axis_myr` 20 | | Forsyth & Uyeda (1975) qualitatively. **Checked 23 Oct against Earth** (`scripts/plate_speeds.py`, Bird 2003, no-net-rotation frame): continental plates 0.5–5.3 cm/yr (Earth 1.2–2.9), oceanic 1.8–11.3 (Earth 1.5–7.5). Earth-like; the fastest oceanic plates ~1.5× Earth's. Kept |
| `arc_H_ocean_m` | **1,000 m** (default since pass 88, 16 Nov; 300 before) | **Measured, adopted pass 88** (Arc Accretion Sweep `sweep-20261115-213654`, arm D, journal 114): arc crust per m² of ocean consumed under `trench_flux` 'consumed', Dimalanta et al. 2002 over Bird 2003's intra-oceanic closing rate; six seeds: A1 28.4 km³/Myr per intra-oceanic km (band 30–95), 0.90 km³/yr of arcs reach the continents over the last 40 Myr (Earth ~1.5). History: computed (thirty-fifth pass): the planet's arcs grow 15 km³/Myr per km of intra-oceanic trench (net of forearc erosion) vs Earth's 30–95 (Dimalanta et al. 2002; crust 20–30 km) ⇒ 0.55–1.7 km per m of convergence at 55 mm/yr. Not to change before the planet's intra-oceanic trench length (54–58k km vs Earth ~17k, inherited from the start) is fixed (candidate B-b). **Thirty-ninth pass: candidate 1,000 m (B-d)**: Dimalanta's 30–95 over Earth's intra-oceanic closing rate (Bird 2003 + CRUST1.0: 20.8k km, length-weighted 61.5 mm/yr) = 490–1,540 m, midpoint 1,000; × Earth's 1.28 km²/yr = 1.3 km³/yr (Scholl & von Huene 2009: 1.5). No planet output used. Tests A1–A3 in `crust_budget`. Pre-check (seed 1001): alone, 93% of new arc crust is subducted; not swept yet. **Fortieth pass:** the six-seed probe (`sweep-20261027-210209`) gives 111–120 km³/Myr per km at 1,000 m because the band law counts node-typed trench (1.8–2.7× H × the consumed area); with `trench_flux` 'consumed' the pre-checks read 31–35 (A1 passes). |
| ↳ (continued) | | To be decided by `Trench Flux Sweep.cmd`. **Eighty-seventh pass:** under 'consumed' H is arc crust per m² consumed, so 1,000 m (Earth's) is the measured value and 300 is no value of that flux (it stood beside the band law's over-count); the condition above was written for the band law. Arc Accretion Sweep: D (pair + consumed + docking, H 1,000) adoptable, C (the same at 300) read only; pre-check seed 1017: D 33.2 km³/Myr per km, C 3.8 |
| `arc_to_continent_thick_m` | 20 km | arc crust becomes "continental" (island arcs 15–35 km thick on Earth) |
| C's class ages (`lithosphere.CLASS_AGE_MA`) | midpoints | the tectonothermal age of each CRUST1.0 type is the midpoint of the time-scale interval its name gives (early Archean 3.2 Ga … active orogens, arcs, rifts 0.033; margins 0.10; platforms 1.52); TC1's own per-cell ages (Artemieva 2006) would replace them. The start joins them to the planet by distance from the continent's edge (`EARTH_LITH_AGE_TABLE`, recomputed by `tests/test_lithosphere.py`) and by the start's craton-age rank within a bin (fifty-sixth pass) |
| `pelagic_m_myr` | **1.1** (default since pass 75, Pelagic Sweep `sweep-20261108-150308`, journal 99; 0 before) | **measured (pass 74, journal 97):** Earth's far-ocean accumulation, GlobSed v3 (Straume et al. 2019) on Seton et al. 2020 floor ages at n = 217, label-free ocean, as grain by the ocean's Athy column (phi0 0.63, c 0.51 /km): sum(a S) / sum(a age) = 1.41 / 1.12 / 1.01 m/Myr at >= 800 / 1,200 / 1,600 km from the continent (trench >= 500 / 500 / 800 km); the planet's own terrigenous cover there is 11 m (Earth 150 m bulk at 55 Myr), so the 1,200 km class is pelagic: 1.1 m/Myr of grain (2.7 bulk; `outputs/planet-calibration/precheck-p74-pelagic/earth_pelagic.py`). **Uniform: assumed** (the carbonate compensation depth's control, fast on young shallow floor, is left out). Booked in crust_budget's ocean-floor sediment ledger since pass 74. Before: off because the floor already carried 1-2 km of exported sediment (the 26 Oct reading: open ocean 186-546 m; by pass 74 the far ocean holds 11 m and the label-free ocean 94 Mkm3 bulk against Earth's 191). |
| `rift_thinning` | 0.6 | stretching factor of a rift gap; Earth β factors to source |
| `rift_width_km` | 100 km (since 24 Oct; 0 before) | **assumed (sourced against Earth, 4 Nov):** half-width of the pure-shear stretching zone (linear taper); Earth necking zones 50–200 km (to source). 3 Nov (pass 62): the planet's margins are 1–2 km thick at 100–300 km from the edge and lack Earth's wide margins (width to 35 km p75 288–424 against 500 km at 1°); one margin found (Guiana: 200–300 km on divergent segments, < 100 km on oblique ones; Loparev et al. 2021). Candidate W: the width from a compilation of rifted-margin sections, tests W1–W4 (journal 84). 4 Nov (pass 63): Earth's necking domain (crust ~30–35 → ~10 km) is 10–100 km wide, median ~50, mean 55 (Chenin et al. 2017, Geosphere 13, 559, Table 2: ~20 dip sections; hyper-extended domain 20–70 km, distal margin 130–240 km, median 165). W is the necking zone (the gap crust breaks up at 10 km, the coupling point), so the measurement is ~50 km; at 46 km cells that is one cell, and as a single taper 100 km stands for necking plus the proximal domain's weak thinning (not sourced). Kept at 100; W not built: the margins' profile against their own interior already matches Earth's (journal 85) |
| `stable_erodibility` 0.15, `orogen_erodibility_tau_myr` 50 (both grids) | | from the test bed. Erodibility from orogeny age only; Earth's erodibility depends mostly on lithology and climate. Bird 2003 orogens give a measured "young belt" map for tests. **25 Oct (twenty-third pass): the 46 km law was calibrated with erodibility 1 in Bird's orogens (16% of Earth's land, 76% of land > 2 km), but the planet resets the orogeny clock only at collision contacts: young-orogen erodibility on 1–2% of its land and 2–4% of land > 2 km; shortening belts and collapsed crust erode at 0.15 (proposal B). Built as `orogen_rule` (default 'collision'; 'belt'; 'strain' with `orogen_strain_rate` 3.5e-9 /yr, M: GSRM v2.1 areal dilatation at which Earth's flagged land equals Bird's orogen land, `scripts/earth_deformation`). 25 Oct (twenty-fifth pass): 'belt' adopted as default by the interior sweep's rule (`sweep-20261024-193840`); it marks 0.40–0.47 of land (Bird 0.16) and thins nothing: the high land is plateau, which a thresholded law cannot lower** 2 Nov (pass 59, recorded erosion, cloud seed 1009): on today's PARAMS the 'young' land is 48.6 Mkm² (Bird 22.4) of mostly plateau eroding at 56 m/Myr against Earth's orogens' 176 (OCTOPUS median): flat, so its erodibility does not raise the rate. Without the collapse flow the belts are 25.8 Mkm² at 184 m/Myr: Earth's rate. |
| `subduction_d0_cont_km` 150, `subduction_sigma_cont_km` 60, `arc_d0_km` 150, `arc_sigma_km` 50 | | arc–trench distance on Earth ~100–300 km: in range, to source |
| `foreland_d0_km` 350, `foreland_sigma_km` 100 (new) | | geometry of the underthrust foreland; Andean foreland widths to source |
| `crust_kappa_normal_m2_yr` 1000, `crust_kappa_m2_yr` 1000, `collapse_thick_m` 45 km, `collapse_scale_m` 6 km, `collapse_max_factor` 200 | | collapse tuned to hold plateaus near ~70 km (Tibet, Altiplano: an Earth target, kind M-target); `kappa_normal` erased 100 km structure in 10 Myr (step 8), so cold-crust flow should come from lithosphere strength. **24 Oct (twentieth pass): `kappa_normal` 1000 is the main thickener of old passive margins (44–109 m/Myr into thin margins); Earth value ~30–40 (10 km lower-crust channel at ~10²¹ Pa s; surviving 180 Myr margins need ≪ 125). Adopted as default 30 (`sweep-20261024-143735`). 25 Oct (twenty-fifth pass): the collapse terms make the plateaus: κ 1,300 / 4,300 / 11,000 m²/yr at 50 / 55 / 60 km of crust, 30 below 45 km, so thick crust spreads until just above 45 km and stalls (0.19 of the continent at 45–55 km vs Earth 0.068; slope of land above 2 km median 1.7–3.0 m/km vs 11.1). M-target (Tibet) → to replace: proposal E, collapse as extension that regains area (replacement order, step 4b)** 1 Nov (fifty-third pass, freeze and look): the > 45 km crust (0.32 of the continent, 98% collided) is never removed in 250 Myr and lies in broad pieces (depth from its edge p50 295 km, Earth 92); the collapse flow spreads it but conserves it. |
| ↳ (continued) | | Next for thick crust: loss of the eclogitised lower crust (R; Earth ~1.1 km³/yr, Clift et al. 2009); this row stays an M-target. 1 Nov (fifty-fourth pass): mafic crust sinks only below ~55–70 km, so R is a cap, not the lever; on one seed the collapse terms off (cold flow 30 kept) move > 45 km 0.25 → 0.11 and the slope of high land 2.6 → 8.8 m/km, at a volume cost (−26%); swept off on six seeds (`Collapse Flow Sweep.cmd`). 1 Nov (passes 54–55): the collapse terms make the plateaus; off, four shape tests reach Earth but export doubles (sweep-20261101-115244); kept until an arm holds every guard. 4 Nov (pass 64): without the collapse terms the no-flow arm peaks at 16.6–19.8 km (crust 93–116 km) on every seed: the collapse flow is what spreads collision volume that lands on one node. Measured replacements built, off: `collision_spread` 'earth' and R (rows below); swept in the Collision Spread Sweep (journal 86). **14 Nov (pass 84, journal 109): `crust_flow_rule` built (off; 'fitted' = these four): 'channel' / 'sheet' / 'rey' replace them by the flow the crust's rheology gives (rows in section 3); Thick Tail Sweep** **15 Nov (pass 85, journal 110): 'rey' adopted (`sweep-20261114-210918`): these four act only under 'fitted', which no longer runs by default; off the F list** |
| `collision_spread` 'earth' (built 4 Nov; default since 6 Nov, journal 88) | M | **'earth' measured:** Earth's crustal thickening rate per unit continental area by distance from Bird's (2003) CCB steps, GSRM v2.1 areal shortening × CRUST1.0 thickness on continental crust > 300 km from SUB steps (Kreemer et al. 2014); half within ~290 km, 90% within ~1,190 km (`crust_kernels.COLLISION_KERNEL`, journal 86). 'node' puts a collision's whole volume on one node (+10–40 km of crust per Myr) |
| `eclogite_rule` 'foundering' (built 4 Nov; default since 6 Nov, journal 88), `eclogite_thick_m` 65 km, `eclogite_tau_myr` 10 Myr | M | **measured / mechanism:** mafic crust crosses the mantle's density at ~60–70 km, neutral at ~65 km / 2 GPa (Chapman et al. 2019); an eclogitised root founders within ~3–15 Myr (Krystopowicz & Currie 2013). Check, not target: Earth's delamination ~1.1 km³/yr (Clift et al. 2009). Journal 86. The model's own density law puts the root's base at the mantle's density at 2.0 GPa / (9.81 × 2,830) = 72.04 km; that depth was swept in pass 161 (journal 221) and not adopted: the bound is not reached, as flow and erosion cap thickening first |
| `crust_density_rule` **'pressure'** (default since 8 Nov, Deep Crust Sweep `sweep-20261108-170150`, journal 101; built journal 100; 'uniform' before), `lower_crust_share` 0.324, `rho_lower_crust` 2,947, `densify_start_gpa` 1.0, `densify_neutral_gpa` 2.0 | as built: one crust density at every depth | **share and density measured** (CRUST1.0 crust types, area means over the continental types; 0.323-0.326 in every thickness bin 30-55 km); **1.0 GPa measured** (experimental petrology, garnet in, Green & Ringwood 1967); **2.0 GPa and 3,300 kg/m3 measured** (Chapman et al. 2019, as eclogite_rule); **linear ramp and equilibrium assumed** (dry granulite can stay metastable, Jackson et al. 2004: the upper bound). Pass 161 (journal 221): Earth's 55–65 km crust stands 1.5× the law's densification above it (near uniform-density Airy; Tibet's eclogitization is kinetically delayed, Hetényi et al. 2007); 'uniform' re-swept on today's default and not adopted (the run's high tail rose by less than predicted on the development seeds). |
| `collision_lithosphere` **'thicken'** (default since 9 Nov, `sweep-20261109-204334`, journal 103; built journal 101, bounded journal 102; 'reset' before) | 'reset': age 0 at collision contacts (journal 78, assumed) | 'thicken': **mechanism** (pure shear, the mirror of the stretching rule), no number; tested against **measured** L–T: Lamb et al. 2020 ds02 (Priestley & McKenzie 2016 lithosphere on CRUST1.0 crust), 6.7–7.4 km per km; the planet 0.24 under 'reset' |
| `lith_frame` **'lamb'** (default since 11 Nov, Lithosphere Frame Sweep `sweep-20261109-222925`, journal 105; built journal 104; 'artemieva' before) | 'artemieva': the C row below (Artemieva's thermal-age L with Lamb's central Δρ 30: two frames) | 'lamb': **measured**, one frame: L by tectonothermal age from Hoggard et al. 2020's seismic lithosphere (SL2013sv; class means on Earth's continent nodes, crust ≤ 45 km, `lithosphere.LAMB_L_KM`, recomputed by `tests/test_lith_frame.py`), monotone by **mechanism** (cooling never thins: pooled where an older class is thinner); Δρ = Lamb's k (10.753 m per km, ds02) × ρ_m = 35.5 kg/m³; reference 130.68 km and top 177.74 km from the same table. Model spread (three other maps): young 84–97, cratons 171–185 km. No fitted number |
| `lith_max_km` 237.6 (8 Nov, journal 102; only under 'thicken') | none | **mechanism** (convective removal of lithosphere thickened past the stable root, Houseman et al. 1981) at a **measured** value (C's own law, Artemieva 2006, at 3.6 Ga, the oldest crust in its data); with it, delamination resets L where `eclogite_rule` founders a root (mechanism) |
| `start_sediment` **'all'** (built pass 89, journal 115; adopted pass 90, journal 116: the Start Sediment Sweep) | 'none': the start carries no sediment (before 17 Nov) | 'continent': **measured**: CRUST1.0 sedthk on the domain of `EARTH_STABLE_CRUST_KM` (Precambrian / platform crust > 500 km from Bird's boundaries) at the same quantiles (`EARTH_STABLE_SED_BULK_M`, p50 600 m, mean 1,331 m bulk), Earth's normal-score correlation with the crystalline crust (`EARTH_STABLE_SED_RHO` −0.309), Earth's spatial correlation of the cover (`EARTH_STABLE_SED_FIELD` (100, 1.5): the random field whose correlation with distance matches it; a start statistic set to Earth's measurement); solid by the continental compaction law. 'all': + `pelagic_m_myr` × the start floor's age (the model's own floor law). Recomputed by `tests/test_start_sediment.py`. No fitted number |
| `start_cover` **'accommodation'** (built pass 96, journal 129; adopted pass 97, journal 130: the Start Cover Sweep) | 'copula': the cover's rank by the crust and the random field above, blind to the start's surface | 'accommodation': **measured**: the copula of the crust and the start's bare level (Airy line of the crust before the rim, C's term of its age, the air-loaded dynamic topography at the start; the model's own terms) with Earth's correlations of the stable cover's normal scores with the crystalline crust and with the bare level b = ETOPO z − S (1 − ρ_s / ρ_m) on the same domain without the ice sheets (`EARTH_STABLE_SED_BARE` −0.333 / −0.787), the measured crust–bare correlation (`EARTH_STABLE_CRUST_BARE` +0.405, pass 209) and the existing sediment field for remaining variance. Recomputed by `tests/test_start_cover.py`. No fitted number |
| `start_lithosphere` **'crust'** (default since 12 Nov, L–T Link Sweep `sweep-20261112-203456`, journal 107; built journal 105; 'distance' before) | 'distance': start ages by distance from the edge and the craton's rank (journal 78) | 'crust': **measured** coupling: per distance bin, the area-weighted correlation of the normal scores of CRUST1.0 total crust and SL2013sv L on Earth's continent nodes (`lithosphere.EARTH_START_RHO`, 0.05–0.37; recomputed by `tests/test_lt_link.py`), a Gaussian copula with the craton rank; the age marginals Earth's table as before (ρ 0 is 'distance'). No fitted number |
| `belt_lithosphere` **'shorten'** (default since 12 Nov, L–T Link Sweep `sweep-20261112-203456`, journal 107; built journal 105; 'reset' before; it acts on ~9% of belt node-steps: the arc reset's form is open) | 'reset': continental arc-belt nodes age 0 every step (journal 78, assumed) | 'shorten': **mechanism** (pure shear of shortened lithosphere, as `collision_lithosphere` 'thicken'), bounded at the frame's top; Earth's SL2013sv under Cenozoic crust is the test (`precheck-p81-ltlink/young_thick_earth.txt`: thin arcs 72–99 km, thick young crust 119–202). No new number |
| events: `split_rate_per_myr` .006, `split_min_area_mkm2` 12, `split_speed_cm_yr` 2, `suture_weakness` .6, `init_age_myr` 170, `init_rate_per_myr` .004, `init_speed_cm_yr` 3, `init_area_ref_mkm2` 2, merge (`merge_contact_km` 1000, `merge_after_myr` 40, ratios) | | `init_age_myr` 170 is close to Earth's oldest ocean floor (~180 Myr, M). Rates checkable against Earth's Wilson cycle and plate-size statistics (Bird 2003: 52 plates, 32 under 1 Mkm²; the planet has ~3 microplates). 4 Nov (pass 63): `split_rate_per_myr` (assumed, constant, ∝ plate area) gives 4–14 rift events per run, spread evenly in time; the run holds 0.38× Earth's 50–200 Myr passive margins (Pangea's breakup; Müller et al. 2019 age grid) at the same margin age. Candidate K: the breakup rate from Earth's record (journal 85). 7 Nov (pass 71): `suture_weakness` lowers the line's cost on belts, which moves the two fronts' meeting line off them, not onto them (the comment said "prefers old sutures"); see `rift_line` |
| `merge_hidden` | **'stack'** (since 29 Nov, pass 125; was 'drop') | defect fix, no number: the merging small plate's continental crust under another plate is carried into that plate's raster (stacked, area-conserving) instead of deleted; the ledger's merge entry −0.03 … −0.21 → +0.006 … +0.028 km³/yr (journal 178) |
| `merge_weld` (pass 156, journals 215–216) | **'shares'** (since 7 Dec, the user's decision on pass 156; was 'copy') | defect fix, Merge Weld Sweep sweep-20261207-121816 / -131012: every veto passes on both sets under the one-sided event-term clause, merges book 0 | defect candidate, no number: 'copy' has each big node copy the nearest small node's column (duplicate reads, unread nodes lost, hidden nodes the weld read carried again, seam copies: seed 1001 merges −3.5% and +6.3% of the small plate's crust); 'shares' is pass 143's conservative weld (`_merge_shares`, `spread_columns`) under any claim rule, which 'coverage' always used |
| `isolated_hidden` | **'keep'** (since 29 Nov, pass 126; was 'consume') | defect fix, no number: a plate node due for consumption whose every raster neighbour is set and stays set keeps its column (it was booked out and refilled from a neighbour in the same step, counting its crust twice); the ledger's holes entry −88% (journal 179) |
| `rift_speed_cm_yr` 3.5 (seventieth pass; **default since 7 Nov**, Rift Speed Sweep `sweep-20261107-191259`, journal 94; 0 = `split_speed_cm_yr`) | M | **M:** the full-rate opening a split across a continent starts with; Earth's rifts open slowly (< 10 mm/yr) and then in a fast phase, > 35 mm/yr within 6 Myr in the South Atlantic, breaking up ~10 Myr later (Brune et al. 2016, Nature 536, 201); K times its splits by Earth's floor production beside continent, i.e. the fast phase. Replaces the assumed `split_speed_cm_yr` 2 for continental splits only; the halves then relax to the force law. Journal 93; adopted on its vetoes (journal 94): over the last 40 Myr the unbroken-rift edge 30.4k → 19.5k km (Earth CRB-near 14.8k), K2 74 → 82k, margin age 81 → 90 Myr |
| `rift_line` (seventy-first pass; 'weak' the default 8 Nov (Rift Line Sweep, journal 95); 'chord' the default 8 Nov (Chord Line Sweep `sweep-20261108-092844`, journal 96); **default 'force' since 8 Nov**, Force Line Sweep `sweep-20261108-124109`, journal 97) | | **'voronoi' assumed (as built):** the cost-distance bisector of two random seeds far apart in the plate (every split halves its plate; belts cheap, so the line avoids them). **'weak' mechanism + assumed (default):** continents deform and break where their lithosphere is weak (Audet & Bürgmann 2011, Nature Geosci. 4, 184: elastic thickness > 100 km in cratons, < 40 km in Phanerozoic belts and along most margins); edge cost = length / strength, strength = C's L(t) / `lith_ref_km` (measured law, Artemieva 2006) × the belt factor; strength ∝ L assumed; the line is still a bisector of two seeds far apart (halves its plate: the seed rule assumed). **'chord' mechanism (pass 72; default since pass 73):** a rift nucleates at a point and propagates both ways to the plate's free edge (Courtillot 1982; Van Wijk & Blackman 2005); plate forces act at its edges, so the cut through the nucleus that needs the least force (cheapest by 'weak''s cost) breaks first; the cut must leave `piece_min_area_mkm2` on both sides (the model's smallest plate). Nucleus uniform on the plate's interior continental nodes (assumed); branch ends > 90° apart seen from the nucleus (assumed geometry: two branches leaving opposite ways); 5° direction bins (`CHORD_SECTORS`, a discretisation). Ocean-only splits keep the bisector. |
| ↳ (continued) | | The criterion is strength alone (the force the cut carries left out: corner cuts win; journal 96). **'force' mechanism + fitted coefficients (pass 73; default since pass 74):** the same nucleus and candidates; the cut nearest failure breaks (opening force / strength; Forsyth & Uyeda 1975; Kusznir & Park 1987, Buck 1991): the plate moving as one under its boundary forces and drag as force_law 'torque' books them (`slab_pull_n_m`, `ridge_push_n_m`, `slab_suction_frac` 0, `basal_drag_pa_s_m`, `keel_drag_factor`, `slab_terminal_cm_yr`: fitted to Earth's plates, planet_reviews.force_balance_earth), the torque the cut carries about split()'s opening pole. Ranking read on the plate's sectors seen from the nucleus (an approximation, used to rank only; the cut checked exactly). Neighbour coupling (collisions) left out (assumed). No cut in tension: the cheapest (as 'chord'). Supercontinent breakup has no driving force under these coefficients (suction 0, no basal traction): open |
| `init_site` (new, sixty-seventh pass; default **'ocean' since 7 Nov**, pass 68) | | M / no value: where spontaneous initiation (`init_age_myr`, `init_rate_per_myr`) breaks a plate that carries continent. As built ('margin') the plate's ocean component holding the old floor breaks away along the coast, cutting a trench along an old passive margin; 'ocean': old floor welded to the continent does not initiate, old floor apart from it breaks off at its edge with younger floor (Izu-Bonin-Mariana's setting). Earth: no unambiguous Cenozoic passive margin turned convergent (Stern 2004; Stern & Gerya 2018); old margins too strong to fail unforced (Mueller & Phillips 1991). Plates without continent unchanged; same draws. On the Start Breakup Sweep's adopted arm 1 of 15 initiations split a plate with continent. `Initiation Site Sweep.cmd` decided: adopted on the vetoes (pass 68, journal 90; acts on 3 of 6 seeds) |
| `split_rule` 'earth' (built 4 Nov; default since 6 Nov, journal 88) | M | **'earth' measured:** Earth's rifted-margin production since 250 Ma per Mkm² of continent by 10 Myr bin (`breakup.EARTH_RIFT_PRODUCTION`: Müller et al. 2019 paleo-age grids, continent beside floor ≤ 10 Myr old > 300 km from pygplates-resolved subduction zones, n = 217; mean 1,553 km/Myr, 7.4 per Mkm²), mapped by time since the start onto 250 Ma … 0; replaces `split_rate_per_myr` for splits across a continent (journal 87) |
| `rift_table` (new, pass 149; default 'first' since 5 Dec, Rift Table Sweep, journal 207; 'all' before) | M | **measured:** which Earth table `split_rule` 'earth' reads. 'all' = `breakup.EARTH_RIFT_PRODUCTION` (every reading; margin beside slow or long-lived spreading counted again in later bins). 'first' = `breakup.EARTH_RIFT_PRODUCTION_FIRST`, each margin once: a margin node carried to t + 10 Ma by pyGPlates' TopologicalModel (Müller et al. 2019 v2.0) that was not then on or one ring from floor ≤ 10 Myr old; all 9,140 observations traced; mean 1,109 km/Myr, 5.29 per Mkm², 0.715 of 'all' (journal 207). No number added |
| `boundary_length` (new, pass 154; default 'contour' since 5 Dec, Boundary Length Sweep, journal 212; 'nodes' before) | M | **measured:** what force_law 'lengths' reads as a plate's trench, ridge and collision length. 'nodes' = its own boundary nodes of that type × h / 2, not a length (journal 211: 0.54 of Bird's trench on Earth's plates; one side's nodes overstate a line by 1.32 on Earth's rasterized boundaries, 1.57–1.78 on the model's). 'contour' = the smoothed contour length of the plate's own boundary beside its nodes of that type (`planet_grid.contour.plate_lengths`; synthetic caps and bands within 0.7% of their true length). No number added |
| `shortening_match` True (built 4 Nov; default since 6 Nov, journal 88) | P | **no value:** the belt takes the trench flux at its own Gaussian weight instead of being renormalised to the nodes it has; removes a grid artifact (a missing belt took a whole foreland's volume) (journal 87) |
| `boundary_min_mm_yr` | 5 | transform threshold |
| start: 12 plates, 5 continental, continental fraction 0.38, craton ages 1.5–3.5 Ga, sutures 0.3–1.5 Ga, crust 38 km ± 1.5 km field | | supercontinent assembly (Pangaea-like). Continental fraction 0.38 vs Earth's ~0.40 (M-ish). **25 Oct: the interior is 37.5 km + 2 km beyond 300 km from sutures + 4 km near sutures + field: p50 39.2–40.1 km, p10–p90 3–4 km wide, and it survives 250 Myr untouched (95–99% of present interior crust). Earth's stable crust (CRUST1.0 Precambrian / platform types, > 500 km from plate boundaries): crystalline p10 / 50 / 90 = 32.9 / 38.2 / 43.0 km (proposal A). Built as `start_crust` 'earth' (M: `EARTH_STABLE_CRUST_KM`); adopted as default 25 Oct (twenty-fifth pass, `sweep-20261024-193840`): median 39.5–39.7 km, < 30 km share up, p10 −1 to −3 km** |
| mantle: hotspot birth .05/Myr, life 60–180 Myr, flux 2,000–15,000 km³/Myr, swell 800 m / 500 km, LIP 0.5–4·10⁶ km³ | | Earth-like ranges (Hawaii flux; LIP volumes) but unsourced in the code |
| `rock_depth_m` (pass 95, journal 126; used by `sediment_rock` 'burial', the default since pass 96) | 2,000 m (bulk) | **onset M, gradient A:** sediment is rock once buried past the onset of quartz cementation, 70–80 °C (Walderhaug 1994; Bjørlykke 1999: compaction mechanical to 2–3 km, > 70–100 °C, chemical below), at Earth's mean sedimentary-basin gradient taken as ~30 °C/km from a 10 °C surface (assumed: source a basin-gradient compilation); one depth for every lithology (mudrocks are compacted to rock by then, carbonates lithify earlier: assumed) |

## 3. Measured, physical or numerical (M / P / N): keep

| Parameter | Value | Kind and source |
|---|---|---|
| `rho_crust` 2830, `rho_mantle` 3300, `rho_water` 1030, `rho_sediment` 2400 kg/m³ | | M (standard values); `rho_sediment` fits thick compacted basins, not the thin deep-sea cover (bulk ~1,900–2,050 near the top: Sykes 1996; 40% of the floor misfit, thirty-fifth pass; candidate B-a: compaction law); built 26 Oct, thirty-sixth pass, default off) |
| `sediment_compaction` (**default True since the thirty-seventh pass**), `rho_grain` 2650, `phi0_ocean` 0.63 / `compaction_c_ocean_per_km` 0.51, `phi0_continent` 0.56 / `compaction_c_continent_per_km` 0.39 | | M: grain density of quartz–clay sediment; Athy's law with Sclater & Christie (1980) shale (oceanic crust) and shaly sandstone (continental crust); pores water-filled. With it `sed` is solid volume and the elevation reads bulk height and mass (B-a). Adopted by `sweep-20261025-201623`: gates pass on 3 seeds, guards hold; deep floor 4,317 m (Earth 4,205 ± 150; control 4,524), ocean bulk sediment 569 m (GlobSed 610). Reviews read runs that saved only overrides with `crust_review.LEGACY_DEFAULTS` (compaction off); runs save `params_effective` since then |
| `piece_rule` (thirty-seventh pass; **default 'plates' since the thirty-eighth pass**), `piece_min_area_mkm2` 1 | | P / M: on Earth a plate is one connected rigid piece; 'plates' makes each detached piece with an interior node its own plate (≥ 1 Mkm²; Bird 2003: the 20 plates ≥ 1 Mkm² hold 98% of the surface) or welds it to the plate around most of its edge (microplate capture, Nicholson et al. 1994). Boundary crumbs (no interior node) are left: no new value. Adopted by `sweep-20261025-220434` (B-b): detached max 0.0018–0.0033 of the surface (control 0.060–0.095); window −100…0 Myr intra-oceanic trench 41.4k (control 55.5k), continental side 30.7k, production 5.15 (5.72), ridge 91.1k, shape ratio 1.57 (Earth 1.51); gates 3 of 3, median 39.2 km, volume −10.8% (control −12.5%), margins pass. `LEGACY_DEFAULTS` reads older runs as 'shared'. Thirty-ninth pass, six seeds (1004–1006 in `sweep-20261026-204140`): T1–T5 pass on six-seed means, guards pass; the .cmd's gate clause failed on seed 1004 (−313 m, one snapshot with 0.064% of the surface in the sample); kept as a recorded exception; the elevation offsets now pool the window (1004: −273 m) |
| `start_plates` (new, thirty-eighth pass; default 'coast' since 6 Nov, journal 89; 'voronoi' before) | | M: 'coast' grows the start's plate seeds only within their own domain, so the supercontinent's plates end at its coast and its rim is a plate boundary (Pangea ringed by subduction: Collins 2003; Cawood 2005). No new value. Start tests S1 continental-side trench ≥ 20k km (T3's lower edge) and S2 its share of subduction ≥ 0.60 (Earth today 30.7k / 51.5k), one-sided because the Triassic held ~1.55× today's subduction (van der Meer et al. 2014). `Coast Start Sweep.cmd` decides |
| `start_poles` (new, thirty-eighth pass; default 'forces' since 6 Nov, journal 89; 'random' before) | | M: 'forces' sets the oceanic start plates' speed and pole from the plate layer's own force law (`_driving`, fully relaxed) with the coast as trench and ocean-ocean boundaries as ridges; continental plates keep their dispersal motion. No new value. Pre-check seed 1001 with 'coast': window T2 32.9k, T3 27.7k, T4 4.23 km²/yr, gates pass; `Coast Start Sweep.cmd` decides |
| `start_breakup` (new, sixty-sixth pass; default 'whole' since 6 Nov, journal 89; 'dispersal' before) | | M / no value: 'whole' puts the whole supercontinent (and the continental plates' cells) on one plate, so it breaks only where the split rule splits it (Pangea moved as one; with `split_rule` 'earth' at Earth's breakup history). As built ('dispersal') it lies on five plates moving apart at 2–4 cm/yr and 10–12% of it on oceanic plates: 4,150 km/Myr of rifted margin at −240 Myr against Earth's 977. Its pole random at the continental plates' 2–4 cm/yr. No new value. `Start Breakup Sweep.cmd` decided (6 Nov): with `start_plates` coast and `start_poles` forces, S1 198 km/Myr (Earth's mean 324), volume −0.8%, label-free area 0.357, interior crust 40 km; adopted as combo-04 of sweep-20261106-211658 |
| `water_volume_km3` | 1.335·10⁹ | M (Charette & Smith 2010) |
| GDH1 ocean depth (`ocean_depth_rule` 'gdh1'; the default to pass 82, D's slab mass still) | 2,600 + 365√age … | M (Stein & Stein 1992), **two basins**: fitted to the North Pacific and the north-west Atlantic. Journal 106 / 107: Earth's normal floor on the n = 217 graph (ETOPO on Seton 2020 ages, the model's own sediment term on GlobSed and crust term on CRUST1.0 taken out) stands 120–220 m above it beyond 10 Myr and flattens at 5.35–5.41 km against 5.65 |
| `ocean_depth_rule` 'earth' (**default since 13 Nov**, pass 83, journal 108: Floor Depth Sweep `sweep-20261113-201653`, every veto passes; the sea −494 → −373 m on the datum, land p50 1,055 → 987 m), 'earth_all' (read only) | `isostasy.EARTH_FLOOR_AGE_MYR` / `EARTH_FLOOR_DEPTH_M` (26 knots, 0–200 Myr) | **M, nothing fitted:** area-mean basement depth by floor age on normal oceanic crust (CRUST1.0 A1, A0; 'earth_all': every dated floor, plateaus in the mean), nodes ≥ 99% dated, monotone by area-weighted pooling (cooling floor never rises), linear in √age between knots, GDH1's shape below the first knot (1.1 Myr), flat beyond 175 Myr; recomputed by `tests/test_ocean_depth.py`. It depends on the ocean's compaction law and the densities (recompute if they change) |
| `ocean_thick_m` | 7 km | M |
| `cont_ref_thick_m` 38 km at `cont_ref_elev_m` 300 m | | M-ish (Earth's mean continental crust ~38–40 km); to source |
| `te_m` / `Te` | 30 km | M range (Earth 10–100 km; constant is a simplification, variable Te planned) |
| `thickening_local_isostasy` | False (built pass 124, off) | mechanism, no number: thickened continental crust and its densified root at local Airy (crust thickens in weak belts). Pre-check seed 1033 failed V3 (merge term); not swept (journal 177) |
| `thermal_water_rule` (pass 137, journal 194; adopted journal 216) | **'below'** (since 7 Dec on `merge_weld` 'shares'; was 'whole') | law, no number: 'whole' water-loads C's whole term where the dry result lies below the sea (a jump of 0.45 \|dl\| at the shore, pass 136); 'below' water-loads only the part of the motion below the sea (local isostasy with the water depth's own load), continuous. Therm Water Sweep (sweep-20261203-200556 / -203845): V5 fails on seed 1006 (a 9,540 m single-node crust spike), not adopted; terrain claim withdrawn (islands +47, crossings -0.7 on 2001-2006); shore step -41 / -56 m and one-cell holes -74 / -79 on both sets. Pass 155 (journal 214, sweep-20261206-130511 / -133501): fails V5 on seed 1001 (8,951 m, a merge-and-foundering tower that forms from the same state under 'whole' too); holes -47 / -69, shore step -63 / -82 m; still off |
| `mantle_water_rule` (pass 167, journal 228) | **'lagged'** | **P**. For slabs and measured fields the previous erosion mask determines which sites amplify the mantle signal by the water factor. Swells stay separate. 'continuous' applies the factor to just the submerged motion at each solve, including swells, after thermal loading. No new gain. Kept off after losses of flat interior and more shoreline crossings in development. |
| `arc_load_rule` (pass 168, journal 229) | **'reset'** | **P**. 'carry' retains the supported construction at conversion up to the difference between the existing conversion and oceanic thicknesses. It travels with the surface, thins with extension and erodes first. No fitted gain or decay. Kept off after losses of flat interior and more shoreline crossings in development. |
| `dock_spread` (passes 138–139, journals 195–196) | **'area'** (adopted pass 139; 'trench' before, 'owner' built and off) | law, no number: 'area' (pass 139): crust docks with the consumed area it came from; a trench node whose Gaussian-weighted band (unit peak) is smaller than that area takes in the other trench nodes it meets walking breadth first over its plate's nodes (across plates for a one-node speck), and the group's volume spreads over the group's band, normalized. Dock Area Sweep (sweep-20261204-190046 / -202654, arm B): largest one-node docking gain 77 / 116 → 12 / 11 km, every veto on both sets. Before: law, no number: 'trench' spreads each docked arc volume over its own trench node's oceanic band (normalized Gaussian, `arc_d0_km` / `arc_sigma_km`); 'owner' routes it first to the nearest trench node of the same plate whose band owns the Gaussian (integral ≥ half a node spacing, as the arc flux). Dock Spread Sweep (sweep-20261203-215100 / -225200): every veto passes, not adopted (funnels onto two-node bands: +78 km in one step, journal 195 §6); 'below' passes every veto on it |
| `subduction_erosion_H_m` | 700 m × v | M: ~38 km³ per km of trench per Myr at 54 mm/yr vs Earth 25–50, conservative 30 (von Huene & Scholl 1991) |
| `rollback_mm_yr` | **9** (since 19 Nov, pass 93; was 17) | M: Earth's mean trench rollback in the SB04 frame, 0.9 ± 3.0 cm/yr over 166 transects (Lallemand et al. 2008 Table 2); adopted with `backarc_extension` by the Back Arc Sweep's rule (its regime split nearest Earth's: extending / shortening 0.39 / 0.19 against 0.11 / 0.21; journal 122). Before: 17, one region (Central Andes, Oncken et al. 2006). Pass 92 (journal 119): on the planet's continental overriding trench it leaves 62% extending and 15% shortening beyond ±5 mm/yr (Earth's continental upper plates 0.11 / 0.21; Lallemand et al. 2008). Earth's mean trench rollback is 9 mm/yr in SB04 (Lallemand 2008 Table 2; NNR 11): an arm of the Back Arc Sweep |
| `rollback_rule` (pass 92; 'fixed' default), `rollback_sb04_mm_yr` 14, `rollback_sb04_slope` 0.24 | | M: 'lallemand': Lallemand et al. 2008's neutral-arc line in the SB04 frame, Vup = 0.24 Vsub − 1.4 cm/yr over 166 transects (NNR 0.32 / −1.9, HS3 0.5 / −2.3), read as the trench's rollback 14 − 0.24 Vsub mm/yr for both branches of u − rollback. SB04: the frame tied to the deep mantle (the model's world frame is its drag's). In the Back Arc Sweep |
| `backarc_extension` (pass 92; **on since pass 93**, journal 122), `BACKARC_PROFILE_KM` / `_W` | 200–1,500 km in 100 km bins | M / P: the extensional branch of u − rollback (Heuret & Lallemand 2005); the arc–forearc block steps trenchward at e = rollback − u, the back-arc band stretches by pure shear (the rift's form, floor `breakup_thick_m`). Band weight measured: Earth's excess thin continental crust (CRUST1.0 total 20–30 km over its share beyond 1,500 km of subduction) by distance to Bird 2003's subduction steps (`precheck-p92-backarc/thin_by_trench.txt`; mean 745 km, sd 340). The step is drawn per node (N: whole 46 km nodes). No fitted number |
| `water_load_rule` **'displaced'** (pass 164, [journal 225](planet-layer/journal/225_2026-12-11_pass-164.md)) | Water displaced as the crust and sediment load the elastic plate | The locally compensated basement already carries its water. Predict the change of water depth at Airy balance and add that mass difference to the dry load. Apply one wet flexural correction for the change in depth caused by bending. No fitted value. The approximation retains the last solve's loading level. Earlier rules remain available. 'column' (pass 95, journal 126) switches the entire continental column at emergence and the ocean load at the uncompensated top. 'parts' (pass 94, journal 124) decides separately for crust and sediment. |
| `arc_accretion` (thirty-ninth pass; **default True since pass 88**, journal 114), `arc_buoyant_thick_m` 15 km, `arc_accrete_upper_m` 3.5 km | | P / M: consumed arc crust docks on the overriding plate instead of subducting: whole excess from 15 km (Cloos 1993: arcs > ~15 km collide), else its upper 3.5 km (Tetreault & Buiter 2014: upper 2–5 km accreted); on oceanic overriding plates spread over the arc band. Pre-checks (seed 1001): arcs lost 0.61 → 0.01–0.06, volume −10.8% → −4.3 / −7.3%, deep floor passes; but the plate layer runs away (34–40 plates, trench 85–100k km): cause open, not swept. Fortieth pass: six seeds show no runaway (32.2 plates vs 27.8, +5.6k km contour subduction, all continental side); arcs lost 0.03 of growth, but 2.2 km³/yr docked on continents from over-counted arcs |
| `trench_flux` (fortieth pass; **default 'consumed' since pass 88**, journal 114; 'band' before) | **Adopted pass 88** (Arc Accretion Sweep, arm D: every veto passes; routed 0.931). Forty-first pass: not adopted under the old test-vetoes (`sweep-20261028-200644`: arm C passes A1–A3 and routed 0.901 but fails T2–T4, > 45 km and margins). | P: Earth's trench fluxes (arc addition, subduction erosion) are per m of convergence per m of trench, i.e. per m² consumed; 'consumed' feeds each term with the oceanic area the trench actually consumed (routed to the overriding plate's nearest band-owning trench node, spread over its band), so it no longer depends on how rough the node-typed boundary is (band law: ocean arcs 1.7–2.7×, continental arcs 1.2–1.5×, subduction erosion 1.5–1.7× the contour's consumption at n = 217; 0.7× at n = 96). No new value. Design check: routed share ≥ 0.9 (pre-check 0.92 with pair polarity) |
| `trench_polarity` (fortieth pass; **default 'pair' since pass 88**, journal 114; 'node' before) | **Adopted pass 88** with arm D (the correctness fix). Forty-first pass: not adopted (arm B fails T4, T5 and the margin guard by small margins; the defect remains in the default path; to return with the next plate-geometry change). | P: one subduction polarity per plate pair, as the overlap resolution already consumes crust (`_ocean_polarity`); the node rule (older ocean subducts, node by node) disagreed at 22% of oceanic overriding-typed nodes, putting arcs on the downgoing plate and slab pull on the overriding one. A correctness fix, not a value |
| `subduction_initiation` (forty-second pass, default 'instant'; candidate 'convergence'), `slab_init_km` 125, `SLAB_BAND_RINGS` 2 | | M / P / N: forced convergence becomes self-sustaining subduction only after ~100–150 km of underthrusting, and the cumulative convergence, not its rate, sets the force balance (Gurnis, Hall & Lavier 2004, G-cubed 5, Q07001; Hall et al. 2003, EPSL 212: ~100 km); 125 is the midpoint. Until then the boundary is CONVERGENT (5): no slab pull, no arc, no subduction erosion, no margin shortening, no added resistance (Hall et al. 2003: resisting forces small). The count lives on the overriding plate's raster (`slab`, km) in a band two rings deep (N: survives the edge moving two cells per step; lets the count spread along the edge by up to two reaches per step); a ridge-typed edge clears it (the slab detaches where the boundary opens); a subduction-initiation event starts with its slab (spontaneous initiation, Stern 2004). Why: the planet's convergent boundary is Earth's length (89.3k vs Bird's 91.8k) but 94% of it subducts (Earth 56%); Earth's slow oceanic convergence without a slab (OCB 17.4k km, p50 7 mm/yr) has no planet counterpart. Forty-second pass: not swept. On the same states (paired probe) it takes ~0.7k km off the intra-oceanic trench (−14k needed) and makes ~1k km of slab-less convergence at p50 9–18 mm/yr: the planet's new convergence starts fast. Returns once slow convergence exists |
| `force_law` (forty-third pass, default 'lengths'; candidate 'torque'): `ridge_push_n_m` 3e12, `basal_drag_pa_s_m` 1.7e15, `keel_drag_factor` 3.4, `slab_pull_n_m` 5e13, `slab_terminal_cm_yr` 8.4, `slab_suction_frac` 0, `convergent_coupling` 0; `BOUNDARY_NODE_H` 0.796 | | P / M / F(Earth) / N: the torque balance of all plates at once (Forsyth & Uyeda 1975). Ridge push **M/P**: half-space cooling of ~80–100 Myr lithosphere (Turcotte & Schubert 2014 eq. 6.405). The other five fitted to **Earth's** plate motions (Bird 2003 poles, NNR, area-weighted velocity misfit) on Bird's boundaries, inside literature ranges fixed beforehand (`planet_reviews.force_balance_earth`): C_b = 2.5e20 Pa s over 150 km; slab pull on the box's upper edge (Schellart 2004: 2–4e13 for upper-mantle slabs); suction fits to 0; coupling fits strong but locks Bird's CCB / OCB (1–2 mm/yr vs 7–13), so off. Earth: variance reduction 0.67 (length law 0.67), slab-less AF, AN, NA, EU, SA 0.7–2.7 cm/yr, Bird's OSR / SUB / OCB / CCB p50 34 / 56 / 15 / 9 (Bird 34 / 54 / 7 / 13); PA, AU, PS miss. `BOUNDARY_NODE_H` **N**: line per one-side boundary node on random great circles (8-neighbour cube-sphere, n = 96 and 217); the planet's rough boundaries have ~0.625 h per node, so boundary forces are ~1.27× too large against drag (not corrected). `tau_speed_myr` 10 (A) relaxes the angular velocity vector. Not swept: on the planet's same states T2 +0.3k km (with the slab gate −1.1k) |
| `arc_H_cont_m` (new) | 750 m | M-derived: Earth's ~1.0 km³/yr at continental margins (Scholl & von Huene 2009) over ~25,000 km of trench (estimate) |
| `keep_deep_sediment` True, `basin_to_continent` False, water inventory, ledger | | P (mass conservation fixes) |
| S, `margin_wedge` (pass 61, built 3 Nov; **default True since 14 Nov**, pass 84, journal 109: Margin Rise Sweep `sweep-20261114-104046`, every veto passes; booked 0.01 km³/yr, the sea +3 m: inert while the deep-sea supply is small): `margin_wedge_profile` (8 points, km / m), `margin_wedge_max_km` 1000, `margin_wedge_boundary_km` 300, `margin_wedge_edge_m` 20 km | | **M, nothing fitted:** the profile is Earth's ETOPO p50 floor (ice out) by distance from the label-free continent (CRUST1.0 crust + sediment ≥ 20 km), ocean nodes > 300 km from Bird PB2002 boundaries, on n = 217 (journal 82 section 4); the masks are that measurement's own domain; 20 km is the label-free rule. Used as a deposition ceiling (capacity), not scored. Pre-check and paired probe (journal 83): builds the rise to the profile where it acts, holds ~7% of the deep-sea supply; reservoir too small to move the sediment route. Pass 83 (journal 108): its room on today's 0 Myr states ~20 Mkm³ of elevation (~35 Mkm³ of bulk sediment, up to ~55 m of sea), on 0.11 of the surface; Earth's profile stands 630–830 m above the planet's floor within 200 km of the edge; today's deep-sea supply 0.13 (whole run) / 0.44 (last 40 Myr) km³/yr |
| `continental_sediment` (new, 24 Oct) | True (`sweep-20261024-143735`) | P/M: deposits on continents are sediment of `rho_sediment`, not crust (twentieth pass) |
| `dyn_lmax` 30, `dyn_slope` 1 | | F in effect: the flat slope was kept because it raised the texture score (journal 55); Earth's spectrum is red above l ~5 (pass 58). Replaced by 'measured' if adopted |
| Measured power table | `VD2020_POWER_KM2`, degrees 1–30, converted to air loading with 2,300 / 3,300 | Valentine & Davies 2020. Recomputed in `tests/test_dyn_measured.py`. The random draws and timing controls were retired in pass 209. |
| Slab flow (introduced in pass 46): `slab_dip_deg` 58, `lm_sink_mm_yr` 12, `flow_z_cut_km` 300, `flow_lmax` 31, viscosity `visc.sh08`, parcel mass (ρ_m − ρ_w)(GDH1(age) − GDH1(0)), `slab_alpha` 'thermo' (pass 51; 'depth' before), `basal_traction` (off) | in the Mantle Flow Sweep | **M / P, nothing fitted.** Dip: Lallemand et al. 2005 (58 ± 14° below 125 km). Lower-mantle sinking: van der Meer et al. 2010, 2018 (10–15 mm/yr). Cut: below cratonic keels, inside Steinberger et al. 2019's 220–350 km. Degrees: the Earth models' truncation. Viscosity: the `sh08` profile (HC / SEATREE; Steinberger & Holme 2008 by name, to be confirmed). Mass: the planet's own GDH1 subsidence (isostasy). α(z): GDH1's 3.1·10⁻⁵ at the surface, Steinberger & Calderwood 2006 below (2.378 / 2.079·10⁻⁵ at 400 / 660 km, 2.5·10⁻⁵ below 670, 1.0·10⁻⁵ at the CMB, their δ_T 5.5, b 1.4 along PREM). Traction: the torque law's own C_b and keel factor. Free slip, uniform g, no self-gravitation (~10% at the lowest degrees). Cloud pre-check: amplitude 2.8× the Earth proxy, because the planet's slab flux is 1.6× Earth's. Six-seed sweep (pass 47): 727 m, 3.3× Earth's whole observed residual topography (Valentine & Davies 2020, ~0.22 km rms air-loaded); not adopted. Solver verified against an independent collocation solution to 4·10⁻⁷ (pass 48). E3 (pass 49): Earth's own subduction history (Müller et al. 2019) through D gives 516 m, 2.3× the observation, with Earth's shape and geography. |
| `flow_power` (journal 132) | `measured` scales each active degree of the slab response to the selected share of measured power. `flow` uses the raw response. The pass 210 trial `bounded` uses the lower of raw and target power and scales the rift velocity by the same amplitude factor. | The scaling uses the measured spectrum above and fixes amplitude even at first activation. The first deep slabs on prescribed Earth activate 178 m RMS at 246 Ma (pass 209). Treating the targets as ceilings gives 1.67 m RMS (pass 210). Those ceilings are empirical assumptions. The pass 211 trial `physical` uses confirmed subducted area instead of boundary flux and applies unscaled stress and velocity. The trench association, depth cutoff, radial viscosity and kinematic descent remain model assumptions. |
| ↳ (continued) | | Pass 50: the viscosity judged on Earth (EGM2008 non-hydrostatic geoid, l 2–8; geoid kernels verified to 10⁻⁷): `sh08` is the only one of four published profiles (Ricard et al. 1993, Lithgow-Bertelloni & Richards 1998, Hager 1984) to fit the geoid (VR 0.505 / 0.510) and none gives the topography (485–530 m), so `sh08` stays (**M**, now tested on Earth's geoid). Pass 51: the parcel's mass at depth from measurement. 'thermo' (**M**): SLB2011 (Stixrude & Lithgow-Bertelloni 2011, via BurnMan) for a GDH1 plate on a 1,600 K pyrolite isentrope; the entropy deficit is kept, so the temperature deficit grows along the adiabat; 1.09–1.60× α(z) below 800 km (±2% over 1,550–1,650 K and 42–85 Myr); tabulated as `mantle_flow.THERMO_F`. Composition (crust + depleted residue, normative lower-mantle modes): cancels to ~1% by mass balance, not added. E3 with 'thermo' 645 m (2.9× the observation); the most favourable measured combination (incl. 15 mm/yr sinking) 498 m: the slab's buoyancy is not the missing factor. Pass 52, the observation where it is measured (Holdt et al. 2022, 1,312 oceanic circles, water-loaded): E3's spread there is 1.23× (1.03–1.46) the whole measurement, but the points' power is short-wavelength; E3's l 1–3 alone exceeds it and the data follow it at 0.28 (0.19–0.38); Holdt's own fit has 0.224 km at l 1–3 (the band's ~0.20 there): the sampling is not the cause. |
| ↳ (continued) | | Open: lateral viscosity |
| `flow_placed` (journal 136) | `earth_corr` assigns max(r_l, 0)² of measured power per degree to the slab pattern. `all` assigns all power. | `EARTH_SLAB_CORR` compares the VD2020 mean with E3 (Müller 2019 slab history). Estimates above degree three are noisy. The default explains about 19% in total. The rest is absent since pass 209. |
| `rift_traction` (pass 103, journal 139; **default True since pass 104**, journal 140: the Rift Traction Sweep, every veto passed) | True: the split rule's forces (`rift_line` 'force') add the basal traction of the planet's own mantle flow, C_b (1 + (keel − 1) c) a (x × v_flow), with the existing `basal_drag_pa_s_m` and `keel_drag_factor`; v_flow is D's free-slip surface velocity, each degree scaled like its topography (`MantleFlow.placed_velocity`) | **P, nothing fitted:** the mechanism (a plate over the divergent return flow of a slab girdle is pulled apart; Gurnis 1988, Zhong et al. 2007) with the model's own flow and drag. Assumed: the per-degree scale of the topography carries to the velocity (exact for loads scaled per degree); the plate-blind part of the field has no flow; the traction enters the split rule only, not the plate motions (`force_law` 'lengths') |
| `return_transfer`, `compose_map` (pass 107, journal 144; defaults 'read' / 'nearest', as built) | 'conservative' (journal 143's arm: every live owned plate node takes the increment of the world node over it, each plate's gains and losses rescaled to the world volume of its nodes), 'matched', 'state' (probe variants); `compose_map` 'matched' (shared reads moved to a free live node within two rings) | numerical rules, no number (none measured, assumed or fitted). The trace (cloud seed 1028) reads all four as no better than the defaults; 'conservative' is rejected (a tower in its full-length pre-check, V5) |
| `remap_rule` (pass 108, journal 145; default 'overlap' since pass 112, journal 153; 'nearest' as built) | 'tent' (the composition interpolates crust, sediment, rock, thermal and formation age from the nearest plate node and its eight neighbours of its crust type, linear along each direction; the increments go back by the same weights; since pass 112, journal 153, material-aware: gains and losses split before mixing, a loss debited by weight x each contributor's material above its floor (oceanic basement keeps `ocean_thick_m`, the forearc law's own floor), gains and losses each closed per plate and crust type by rescaling only the nodes that took them, a shortfall booked; pass 109's additive correction removed), 'overlap' (first-order conservative remapping: each world cell's overlap with the plate cells, sampled at nine points; the return weights are those overlaps in area) | numerical rules, no number (none measured, assumed or fitted). The floor trace (cloud seed 1028) puts the composition's per-step jump in the plate rasters' departure from the world; both cut the end-of-step holes and crossings on the trace; 'overlap' is swept in the Remap Sweep, 'tent' is not (its rasters roughen). Pass 110: 'overlap' failed V3 there (the rift's opened area, below); in the Rift Area Sweep with `rift_area` 'plates'. Pass 112: adopted with the other (the Transfer Sweep: every veto on 1001–1006 and 2001–2006; a numerics fix; the terrain prediction failed on the land fraction, −2.4 points) |
| `therm_read` (pass 114, journal 159; default 'nearest' since pass 115, journal 161; 'remap' as built) | 'nearest' (under `remap_rule` 'tent' / 'overlap' the lithosphere's thermal age is read at the owner's nearest plate node, as the crust type and orogeny age are, so the write-back of a changed age returns the parcel's own age plus the event's change; the other fields keep the remap) | numerical rule, no number (none measured, assumed or fitted). Pass 113: the nine-point mean age written back on every age change ratchets the continent's mean L by +60.8 km over 250 Myr (L is far from linear in age). Swept in the Thermal Read Sweep (pass 114). Pass 115: adopted as a defect fix (every veto on both seed sets once the basement check counts only unbooked thinning; user, 28 Nov); no terrain claim, its prediction failed on crossings and the shore step |
| `claim_rule` (pass 141, journal 198; 'nearest' as built) | **'nearest'** (each plate claims the world node nearest its rotated position, if that node is in its mask); 'coverage' built and off | numerical rule, no number: 'coverage' smooths each plate's mask once (area-weighted 3 x 3 node mean, plate frame) and samples it at the cell's nine overlap points; new crust only where total coverage <= 1/2, contested only where >= 3/2 (plates covering >= 1/2 claim), otherwise the plate covering most owns; a claimed cell reads the nearest in-mask sample node; a plate node is hidden only if its own plate's world nodes did not read it; plate nodes are added only over new crust. Fixtures (precheck-p140-transform): shear and co-rotation create and consume nothing; opening rate 97-108% of analytic with a one-off lag up to 2.3 steps. Ownership Sweep (sweep-20261205-095321): fails V3 (update share -0.24 ... -0.32 against -0.124 ... -0.005), prediction failed (holes +5.9, young floor flat); not adopted. Pass 142 (journal 199): a continental plate node is hidden only under continent (the false subduction of margin peninsulas, cont_subducted -0.42 km^3/yr, removed); Margin Keep Sweep (sweep-20261205-114035 / -121253): holes and merges create +0.2 ... +0.6 km^3/yr on every seed; not adopted. Pass 143 (journal 200): continental refills spread their source's column, the merge weld moves the small plate's crust whole; Refill Spread Sweep (sweep-20261205-132826 / -140206): holes, merges, cont_subducted 0 on 12 seeds, V3 in range; basement veto fails on seed 2006 (5.8 km^3 unbooked); not adopted. Pass 243 adds experimental `local` with measured ocean footprints, sliding contact reads, trench transport and continued burial from simulated history. Requires ring normals. The mantle source stays as selected by `flow_power`. [Journal 305](planet-layer/journal/305_2026-12-16_pass-243.md) |
| `rift_area` (pass 110, journal 148; default 'plates' since pass 112, journal 153; 'world' as built) | 'plates' (the pure-shear zone strains by the area the owning plate's raster switches on over each gap this step, so the zone gives exactly the new plate nodes' crust; a gap no plate opens over takes no volume) | numerical rule, no number (none measured, assumed or fitted). On the warm state (cloud seed 1028) the plates open ~0.91 of the gaps' world area, and under 'world' the new plate nodes take 0.47 km³/yr less crust than the zone gives. Pass 112: adopted with the other (the Transfer Sweep: every veto on 1001–1006 and 2001–2006; a numerics fix; the terrain prediction failed on the land fraction, −2.4 points) |
| C, the continental lithosphere (`lithosphere` 'thermal_age', **built 1 Nov; PARAMS since 7 Nov**): `lith_L0_km` 93.6, `lith_rate_km_myr` 0.04, `lith_drho_kg_m3` 30, `lith_ref_km` 130.67 | | M: L = 93.6 + 0.04 t km (Artemieva 2006, TC1, regression over continental geotherms); Δρ of the mantle lithosphere against the asthenosphere 20–40 kg/m³ (Lamb et al. 2020; 30 central, 20 / 40 not arms); L_ref Earth's continental area mean of L from the CRUST1.0 age map (computed, not fitted). Replaces nothing fitted: the planet had no lithosphere term (journal 77). Pre-check (journal 78): C moves the coast-to-interior fall below the Airy line by −272 m on seed 1007 (Earth −773); the fitted random dynamic topography works against it there. Not adopted by C1/C2 bands twice (journals 79, 81); swept again on today's model (`Craton Lithosphere Sweep.cmd`, pass 68, adopted on the vetoes; seed 1010 pre-check: land p50 −209 m). **Adopted 7 Nov** (pass 69, `sweep-20261107-144712`, with the elevation gate reading C's term, journal 92): interior z − Airy +205 → +100 m (Earth −367), coast-to-interior term −234 m (Earth's law on its own ages −238) |
| `m` 0.4 (n = 1) | | M range (m/n 0.35–0.6 in channel profiles) |
| `Sc` 0.05 | | **contradicted at 11.53 km:** Earth's surface on that grid exceeds 0.05 on 3.1% of land (p99 0.076); at 46 km p99 is 0.036 (fifteenth pass) |
| `shelf_depth` 10 m, `shelf_gradient` 1.2 m/km, `shelf_wave_base_m` 50 | | M-ish (Earth shelves 1–2 m/km) |
| `K` 8·10⁻⁵, `Kd` 50, `Kd_marine` 2·10³ (11.53 km) | | tuned in the test bed at 11.5 km cells (how, to be checked in `docs/tectonic-prototype.md`; scale-specific effective values); the 11.53 km law gets the same steady-state test |
| `marine_diffusion` (pass 97, journal 130; default 'none' since pass 98, journal 131) | 'uniform': the plate layer (46 km) runs the kernel's `Kd_marine` 2·10³ m²/yr, tuned at 11.5 km, on every sea node shallower than 1,000 m at every depth alike (**fitted, scale-specific, never read at 46 km**) | **'none' (default since 21 Nov, Marine Diffusion Sweep `sweep-20261121-095209`)**: off on the plate grid; marine transport is the shelf law (Kaufman-form decay with depth; its κ still band-picked, line above) and the deposit-only gravity paths. Removes a value; adds none |
| `dt_myr` 1, `erosion_substeps` 4, `dt` 50 kyr, `hidden_steps` 3, `threads` (ducc0's adjoint transforms on one thread since pass 104, so a run repeats itself); `threads` also sets the parallel kernels' threads (journal 154), whose results do not depend on the count, 1,000 km margin reach, 30% caps per step, sea seeds below −1,500 m | | N |
| `density_scale` 0.78 (coupling) | | P (matches broad isostatic uplift between the two crust densities) |
| L window 30 Myr | | decision (sect. 8; 20 / 40 Myr to test) |
| `crust_flow_rule` 'rey' (default since 15 Nov, pass 85; 'channel' / 'sheet' options): `flow_heat_upper_w_m3` 1.0e-6, `flow_heat_lower_w_m3` 0.4e-6 | | **M:** Hasterok & Chapman 2011 (upper crust 1 µW/m³; lower crust 0.4 from exposed granulite terranes); with `lower_crust_share` 0.324 a 40 km crust's bulk is 0.81, inside Jaupart et al. 2016's 0.65–0.87 (Archean to Phanerozoic). Pure shear: thickening carries the sources down |
| `flow_t_lab_c` 1,175 °C | | **M:** the isotherm Hoggard et al. 2020 map as L (their LAB proxy), whose L the planet's Lamb frame uses |
| `flow_law_upper` (1.1e-4 MPa⁻⁴ s⁻¹, n 4, Q 223 kJ/mol), `flow_law_lower` (10^2.6 MPa⁻³ s⁻¹, n 3, Q 356 kJ/mol) | | **M (laboratory):** wet quartzite, melt-free (Gleason & Tullis 1995); wet anorthite, dislocation creep (Rybacki & Dresen 2000). Simple shear in tensor form, 3^((n+1)/2) A τⁿ |
| `flow_k_crust` 2.5, `flow_k_mantle` 3.0 W/m/K, `flow_t_surface_c` 10 °C | | A (typical values). Check: a 40 km crust over 178 km gives a surface flux of 47 mW/m², the Moho's 15 (Earth's cratons ~40–45 and 10–15, Jaupart & Mareschal 1999) |
| `flow_pinned_km` 290 ('rey') | | **M:** half of Earth's collisional crustal thickening lies within 290 km of Bird's CCB steps (`crust_kernels.COLLISION_KERNEL`, GSRM v2.1): the reach of the fixed-boundary mode |
| `flow_kappa_max_m2_yr` 2·10⁵ | | N: today's collapse ceiling; at it a node step relaxes in ~10 kyr and a 300 km edge in ~0.5 Myr, inside one step; the share of edges at it is booked |
| `flow_slope` 'uniform' (default), 'column' tested in pass 165, journal 226 | | **P**. The uniform slope coefficient is 1 − ρc/ρm. The column option subtracts the thickness derivative of the bare column’s pressure-dependent excess mass divided by mantle density. This changes the driving stress used to build both rheology tables. No fitted gain. Kept off after the development loss of flat interior. |
| `flow_geotherm` 'steady' (as built; 'transient' built pass 163, journal 224, off until its sweep), `flow_kappa_thermal_m2_s` 10⁻⁶ | | **P / M:** 'transient' carries `cold`, the thickening (collision volume, margin shortening) not yet warmed; the flow reads the steady geotherm of the column before it, stretched to T (pure shear keeps the rock's temperature; England & Thompson 1984). cold decays with τ = L² / (π² κ), the lithosphere's slowest conductive mode (L from C); κ 10⁻⁶ m²/s is the measured thermal diffusivity of crust and mantle rock (Turcotte & Schubert). No value fitted |
| `sediment_entrainment` **'cover'** (default since pass 86, Sediment Cover Sweep `sweep-20261115-141434`, every veto passes; 'bedrock' the default until then) | | **P:** a rule, no number. 'bedrock': `erosion_theta` holds on every surface (sub-threshold nodes only receive sediment; the continents redeposit 90% of what they erode). 'cover': θ is bedrock's (what OCTOPUS ¹⁰Be basin rates measure); the sediment layer is entrained by the same K, m, G at θ 0 down to its base (alluvial transport needs far less stream power than rock incision). Sediment Cover Sweep (journal 110) |
| `sediment_rock` **'burial'** (built pass 95, journal 126; adopted pass 96, journal 129: the Rock Cover Sweep) | 'none' (before 20 Nov): the whole sediment layer loose | **P, no new erosion number:** 'burial' carries a rock layer per plate; sediment below `rock_depth_m` (bulk) lithifies and the start's continental cover (Earth's stable platform cover, CRUST1.0; Palaeozoic–Mesozoic rock) starts as rock; only the loose top is the 'cover' law's cover, rock erodes by the bedrock law (K, θ as crystalline: assumed for sedimentary rock; Moosdorf et al. 2018's lithological erodibility index a later refinement) |
| `kernel_units` **'column'** (built and adopted pass 132, journal 186: the Kernel Units Sweep, every veto passes) | 'surface' (before 2 Dec): the kernels' surface change booked as solid sediment, their loose cover a solid thickness used as a height | **P, no number:** every surface process (rivers, sea and deep-sea deposits, margin wedge, creep, wave transport) carries solid volume; its laws act on the bulk surface; the bulk per solid is the derivative of the model's own Athy column, 1 / (1 − φ0 e^(−c h)), with b = 1 for eroding bare crust. The compaction law stays reversible (an existing choice) |

## 4. Replacement order (proposed)

The F values interact, so they are replaced in an order where each step has an Earth test that does not depend on
the next ones:

1. **Mass budget at margins**: built and swept (`sweep-20261023-192601`, thirteenth pass). The realistic values
   (`margin_shortening`, accretion 0.13) cut the export to 11–13 km³/yr but lose 16% of continental volume and a
   third of the high ground, because the export is still 2–3× Earth's. Not adopted yet; they return after step 3.
   Still to do with Earth numbers: `pelagic_m_myr` is measured (pass 74) but uniform (its CCD control, assumed).
2. ~~**Plate speeds**~~ checked 23 Oct: Earth-like (thirteenth pass); nothing to change. 26 Oct (thirty-sixth pass, `scripts/trench_origin.py`): the speed law applied to Earth's plates with Bird's
   boundary lengths gives Earth's speeds within 9% area-weighted (single plates miss: AN, IN, EU); the planet's fast
   oceanic plates come from slab added by detached plate pieces, not from the law.
3. **Erosion law at steady state** (46 and 11.53 km): K, θ, Kd from measured erosion rates and relief of Earth's belts
   and cratons, not from the planet's bands. Replaces `erosion_K_factor`, `erosion_theta`, `erosion_Kd_factor` and the
   landscape `THETA`.
4. **Rifted margins**: breakup at Earth's 5–15 km with the mechanism that keeps thin margins (necking width,
   sediment as its own layer of density 2,400), replacing the fitted 17.5 km.
4b. **Thick-crust collapse** (next, twenty-fifth pass): the collapse diffusion (`crust_kappa_m2_yr`,
   `collapse_thick_m`, `collapse_scale_m`, `collapse_max_factor`, tuned to Tibet-like plateaus) replaced by
   extension of thick, non-converging crust that thins it to Earth's post-extension thickness and regains area
   (plate split + pure-shear rifting, no breakup). Earth references and tests first (plan doc, twenty-fifth pass).
   25 Oct late (twenty-sixth pass): references measured, tests proposed, onset / end / rate sourced (onset ~45–50 km
   with no active convergence, end ~30 km, strain rate ~1–5e-8 /yr). The diffusion is the fixed-boundary mode of
   collapse (Rey et al. 2001) and its κ at 50–60 km matches a 15 km channel at 10¹⁹–10²⁰ Pa s: replace its threshold
   and e-fold with a channel law, or keep, is a design question; the missing part is the free-boundary mode (E).
   Twenty-seventh pass: E built, default off (`extension`, `ext_*`; values sourced, none fitted); the diffusion is kept
   for the first sweep so E is measured alone (`Extension Sweep.cmd`).
   Twenty-eighth pass: E not adopted (0 of 4 E tests; the "held" rule shields 81–100% of the thick crust).
   Twenty-ninth pass: E2 built, default off: `ext_held_rule` 'direction' (held pieces are cut across their long axis,
   not exempt; mechanism, Tibet), `ext_hot_myr` 100 Myr (measured/mechanism: delay of 0–100 Myr between thickening and
   extension, Sonder et al. 1987; observed 0 / 20–40 / ~70 Myr), the thickening clock's threshold is the measured
   `orogen_strain_rate` (no new value). Sweep: `Extension2 Sweep.cmd`.
   Thirtieth pass: E2 not adopted (trigger reach 0.01–0.04). Thirty-first pass: E3 built, default off:
   `ext_clock_flow` (the clock carried by the collapse flow), `ext_cut` 'band' (a microplate between two transforms),
   `ext_pair_motion` 'union' (the pair moves under the forces on it as one plate); no new value.
   Thirty-second pass: E3 not adopted (1 of 4 E tests; 60–70% of band events lost when the microplate docks).
   Thirty-third pass: E4 built, default off: `ext_side` 'free' (the band side whose far edge faces fewer collision
   nodes moves; mechanism, Rey et al. 2001; no new value). Its pre-check found a general defect: boundary typing
   (below, `boundary_normal`). Sweep with both: `Typing E4 Sweep.cmd`.
   Thirty-fourth pass: E4 not adopted (0–1 of 4 E tests; ledger guard fails; on ring typing at 45 km its design checks
   pass: lost 0.33, far side 0.07). Next: item C (thickness–elevation from the lithosphere's thermal state).
   **29 Oct: the E–E4 code was removed** (all four were rejected; `extension`, `ext_*`, the thickening clock and the
   snapshot fields `extension_age_myr` / `thickening_age_myr`). It is in the repository history before commit
   "Remove the rejected extension code", if a later design wants it back.
4c. **Boundary typing** (thirty-third pass): `classify_boundaries` typed a node by one grid neighbour's direction, so
   transforms that do not follow the grid were typed ridge / collision / subduction (pure transforms on random great
   circles: median 30% typed transform). `boundary_normal` 'ring' takes the normal from the node's two-ring
   (96-100%). A correctness fix, not a value. **Default 'ring' since the thirty-fourth pass** (`sweep-20261025-170555`:
   its control passes the gates and guards on 3 seeds; node typing failed the elevation tests on 2 of 3 by the
   young-ocean offset). Every band is reread after it (control numbers in the plan doc's thirty-fourth pass).
5. **Dynamic topography**: amplitude and spectrum from one published global estimate, used as is.
6. **Shelves**: κ and cliff retreat from published values.
7. **Coupling**: belt shapes from mechanism instead of the 80 km smoothing.

After each step the bands are read, not fitted. A band that then fails points to a missing mechanism, which is the
next item, as with the shelves and the deep-sea sink.

## Historical diagnostic only (12 Dec, pass 172)

Earth Start infers one initial crystalline thickness field using 250 Ma PALEOMAP
ranks and area quantiles within the Müller material mask. Bounds use the
existing oceanic thickness and foundering depth. The iterative surface solve
stops below 1 m maximum thickness correction and 0.01 m loading sea change,
and fails after 80 iterations. These are numerical tolerances. The initial
map is input to this test. No inferred thickness, motion schedule or new
parameter enters production worlds. [Derivation and checks](planet-layer/journal/233_2026-12-12_pass-172.md).

### Historical motion and slab prior (pass 173, diagnostics only)

The source for rigid stage vectors is Müller et al. (2019) v2.0.
Nearest rigid motion for networks and missing stages is an approximation.
A change of plate can move a column to its nearest vacant site or an
immediate neighbour in the new frame. The area ratio preserves volume.
No parameters in generated planets change.

The optional prior uses Müller et al. (2022) mantle-frame rotations and
ocean-age grids. Sampling every five Myr on 50 km trench segments and
seeking an ocean age 50, 100, 150 or 200 km toward the downgoing plate
are numerical choices. There is no replacement age on failure. The 701
tie at 250 Ma assumes a common African frame across the two releases.
The 2° residual limit on the seven tie plates is a diagnostic guard.
Descent, thermal mass, viscosity and spectral power retain their existing
values. An inherited record begins with the slab component fully active.
[Tests and caveats](planet-layer/journal/234_2026-12-12_pass-173.md).

### Continental return and mantle support (pass 174)

For a continental thickness loss that would exhaust a previously
surviving column under volume rescaling, use a common multiplier
on logarithmic thinning strain among the same loss contributors.
Bracket by doubling, then bisect 52 times for double precision.
The group target and available mass set the scale. No new physical
parameter or thickness minimum. Infeasible losses remain booked.

The historical `--slabs-only` experiment omits the unrelated dynamic
component without reallocating its power. Slab calibration, hotspots
and initial sediment formation remain unchanged. The 300 km interior
and 500 m depth thresholds and 16 background draws are diagnostic.
[Tests and limits](planet-layer/journal/235_2026-12-12_pass-174.md).

### Historical restarts and transient heights (pass 175)

No physical parameter changes. Optional prescribed restart ages
240–1 Ma are the departure ages with cached motion stages. Maximum
height before erosion comes from the existing initial surface of
the erosion step. This additional diagnostic leaves the committed
8,850 m integrity check unchanged. The 450 km regional radius,
five-step recurrence check, independent mantle histories and
transfer alternatives are confined to the
[diagnostic experiments](planet-layer/journal/236_2026-12-12_pass-175.md).

### Prescribed plate retirement (pass 176)

No physical parameter changes. With `--separate-grids`, exposed
cells left on a retiring grid vote by area for its rotation
at each step, breaking ties by lowest reconstructed ID. Buried
material follows that grid. These are discrete approximations
to reconstructed boundaries. The 450 km radius, twofold cost
limit and half-percentage-point mismatch allowance are
[diagnostic criteria](planet-layer/journal/237_2026-12-12_pass-176.md).

### Collision delivery diagnostics (pass 177)

No parameter changes. The ten-step probes classify one or two
connected cells as tiny, increments of 10 km or more as extreme
and integrate height above 8,850 m before erosion. Local exchange
uses the existing graph neighbourhood, kernel weights and plate
assignment. Reciprocal exchange holds unread amounts fixed and
limits pair flux by the larger of the two neighbourhoods' weighted
areas. The omitted deposit case removes mass for attribution only.
[Protocol and results](planet-layer/journal/238_2026-12-12_pass-177.md).

### Waterline and support tests (pass 178)

No parameter changes. The 300 km interior, 100 km edge sensitivity,
500 m deep-water threshold and −2 km contour for the frame check
are diagnostic. Shifts are chosen independently at each date and
reading to bound the performance of a uniform change. The mantle
restoration moves earlier values to matched positions at fixed
water volume. No shifted waterline or rotated field enters the
simulation. [Methods](planet-layer/journal/239_2026-12-12_pass-178.md).

### Pass 179 · Historical crust mask experiment

Earth Start keeps the default 1.335 billion km³ water inventory and reports geographic disagreement
without shifting the sea. The maximum inversion iterations increase from 80 to 120 for modern relief.
Stopping tolerances stay fixed. Optional `--reconcile-coasts` replaces dated ocean under dry 250 Ma
relief, returns the closest equal area from the deepest submerged continental sites to ocean and
copies ages from the nearest surviving ocean on the grid. The 300 km limit belongs only to the
margin sensitivity test. No generated planet parameter changes.
[Measurements and limitations](planet-layer/journal/240_2026-12-12_pass-179.md).

### Pass 180 · Earth Start lowlands

No change to initial conditions, solver settings or generated planets. The short replay now
tracks starting continental land above zero and at most 200 m high. Heights use the published
state precision. A plate or crust mismatch at any one-Myr read ends the path. Area weights
refer to the initial grid. The 300 km interior and boundary bands and two future mantle
redraws are diagnostics. [Results](planet-layer/journal/241_2026-12-12_pass-180.md).

### Pass 181 · Coastline collision check

No solver or water inventory change. Optional `--reconcile-coasts motion` projects candidate
continental additions with the 250–249 Ma Euler vectors held constant at one Myr intervals
over the ten Myr Earth Start replay. Keep the dated ocean age if another original continent or
higher proposed site is encountered. Break elevation ties by lower plate index. The exchange
budget is global. Reversing velocities, excluding the same area by boundary distance and
balancing crust by plate are probe controls only. The 40 Myr check found peaks over 8850 m.
[Results](planet-layer/journal/242_2026-12-12_pass-181.md).

### Pass 182 · Connected coastline extensions

Optional `--reconcile-coasts attached` applies the existing motion check, then labels
connected components of dry sites on the native graph with all cross-plate edges removed.
Excluded additions cannot bridge components. Only components containing original continental
crust above zero in the 250 Ma relief can add continent. This uses no new distance, speed,
age or height setting. Keep the same global exchange, water volume and default.
[Results](planet-layer/journal/243_2026-12-12_pass-182.md).

### Pass 183 · Initial mantle uncertainty

The optional `--slabs-mean-start` replaces only the 250 Ma draw of the zero-mean
Gaussian background with its expectation before inverting relief. The measured slab
share, initial sediment and thermal state, hotspots, later draws and existing interpolation
are unchanged. Background variance is reduced until 210 Ma. The paired 40 Myr test missed
its lowland and endpoint targets. No new fitted value or physical default.
[Results](planet-layer/journal/244_2026-12-12_pass-183.md).

### Pass 184 · Modern Earth Start comparison

The aligned control uses measured native elevations in the existing thickness solver.
The experimental ocean estimate limits degree 1–30 mean square to the existing measured
air-loaded power divided by 4π. The 100 iterations, half-coverage masks, 10° paired blocks
and 10 m height check are diagnostic only. No parameter, water or historical default changed.
[Results](planet-layer/journal/245_2026-12-12_pass-184.md).

### Pass 185 · Thermal history test

Replay the reconstructed log thickness change in 1 Myr increments using the existing
thermal age law. A 1e-10 tolerance separates numerical noise from deformation. The
longitude control shifts whole histories halfway around occupied points per degree
of latitude. The second read uses 20 midpoint ranks of the existing distance prior.
Heat flow is a diagnostic only. No physical setting changed.
[Results](planet-layer/journal/246_2026-12-12_pass-185.md).

### Pass 186 · Continental heating reach

A static reconstruction diagnostic uses the existing 30–270 km continental belt.
The 25 km trench sampling, 250 m elevation controls and NAVDAT ages are diagnostic
only. The additional Laramide reset at 48 Ma follows the mapped polygon's end. It
is a regional sensitivity, not a measured thermal event. No new physical settings.
[Results](planet-layer/journal/247_2026-12-12_pass-186.md).

### Pass 187 · Shallow slab geometry

The diagnostic integrates normal trench retreat for 12 Myr using the
[Andean stationary bend interpretation](https://doi.org/10.1038/ncomms15249).
The initial 150 km bend distance and 30 km inner edge use the model arc as
proxies. The 100 km distance bands for displacement, 1 Myr event tolerance
and 1° latitude check are diagnostic choices. The prediction failed the
transfer test. No physical setting changed.
[Results](planet-layer/journal/248_2026-12-12_pass-187.md).

### Pass 188 · Modern slab depth and dip

Use 25 km distance bands and the existing outer arc distance of 270 km for the inland comparison. The mapped 90th percentiles describe overlap only. No setting changed.
[Results](planet-layer/journal/249_2026-12-12_pass-188.md).

### Pass 189 · Incoming age and offshore relief

Sample present incoming floor 100–300 km offshore at 10 km spacing and inland slab at 300, 350 and 400 km. The first 100 km depth crossing tests coverage. These are diagnostic distances only.
[Results](planet-layer/journal/250_2026-12-12_pass-189.md).

### Pass 190 · Age of subducted floor

Trace a rigid horizontal extension for up to 20 Myr. Require a second dated snapshot and trench distance within one step of plate travel plus 46 km. No age, gain or removal setting adopted.
[Results](planet-layer/journal/251_2026-12-12_pass-190.md).

### Pass 191 · Inland upper plate structure

Compare upper plate columns 600–1,000 km from Bird trenches every 50 km. At least half the samples must be continental. Uses no measured LAB thickness or local elevation for placement.
[Results](planet-layer/journal/252_2026-12-12_pass-191.md).

### Pass 192 · Compacting lake deposits

`lake_fill_rule='exact'` in the column kernel. For spill depth D, initial height h relative to the sediment base and cell area A, retain at most A × [F(h + D) − F(h)] solid. F is the pass 132 solid column including the linear crust cut below its base. Invert F for a partial fill. Unit bulk retains the prior arithmetic. No extra parameter fitted. `linear` uses the starting bulk per solid for historical replay.
[Results](planet-layer/journal/253_2026-12-12_pass-192.md).

### Pass 193 · Competing crust withdrawals

`PlateSim._funded_flow` recomputes conservative flow with rift thinning paid first on any overdrawn donor. Other donors retain their simultaneous calculation. Each failed attempt discards its diagnostic totals. No adjustable parameter. `margin_budget.flow_overdraw_nodes` counts revised donors.
[Results](planet-layer/journal/254_2026-12-13_pass-193.md).

### Pass 194 · Complete prescribed host searches

No new motion parameter. Keep the original neighbour radius, assignment mask and distance order. Continue to the next eligible rank after a contested destination. The saved `complete_host_search` flag identifies this rule. Missing means the former stopping rule. Matched arms may change a physical law but not the water inventory or historical initializers.
[Results](planet-layer/journal/255_2026-12-13_pass-194.md).

### Pass 195 · Lake storage during incision

Keep `lake_fill_rule='exact'` in the column kernel. The optional `coupled` estimate deducts the same solid lake capacity during each discharge iteration as on final routing. Only the final traversal books the solids. No new water, erosion constant or memory.
[Results](planet-layer/journal/256_2026-12-13_pass-195.md).

### Pass 196 · Balancing retiring material

Historical probe only. Solve the area imbalance with graph conductance proportional to the geometric mean of cell areas divided by squared centre distance. Send all five fields along the resulting edges. No change to `merge_weld='shares'`.
[Results](planet-layer/journal/257_2026-12-13_pass-196.md).

### Pass 197 · Transfers before welding

The direct-transfer probes keep the ordinary radius and eligibility test. Exposed donors move only to vacant sites in the assigned territory. Neither variation passed the full test. No new driver setting.
[Results](planet-layer/journal/258_2026-12-13_pass-197.md).

### Pass 198 · Funding both sides of a back-arc advance

A band must supply the existing 10 km breakup thickness times the actual receiving area to make a new continental site. Sum the fronts on one site. Recompute any withdrawal that would use the donor reserve with the remaining material. Cancel the advance and its thermal change if funding fails. Older runs missing `backarc_strip` mean `any`. A conservative weld with no continental reader uses the existing area conversion at the rotated location. Old prescribed checkpoints retain the former behaviour. No fitted number or water change.
[Results](planet-layer/journal/259_2026-12-13_pass-198.md).

### Pass 199 · Arrival area at a plate merger

Restrict the arriving area to one cell per receiving cell when possible. Saturated components share excess in proportion to area. Existing host crust stays in place. Rejected on the paired historical events. No generator change.
[Results](planet-layer/journal/260_2026-12-13_pass-199.md).

### Pass 200 · Exposed and hidden plate transfers

Keep `merge_weld='shares'` and the original hidden carry. The proposed dual graph follows actual edges in either continent. Buried material uses the receiving graph in a second transfer. No fitted radius or additional material.
[Results](planet-layer/journal/261_2026-12-13_pass-200.md).

### Pass 201 · The full prescribed transfer trial

The precision test bounds each stored column by the nearest float32 value. The transport trial does not change defaults. A 20% median improvement relative to free Earth remains necessary for the atlas test.
[Results](planet-layer/journal/262_2026-12-13_pass-201.md).

### Pass 202 · The high after a free merger

The ordinary free merger remains in use. Tests shared the exposed contributions on both continental grids while leaving hidden transfers alone. They add no parameter to the production model.
[Results](planet-layer/journal/263_2026-12-13_pass-202.md).

### Pass 203 · Finished heights between saves

The 8,850 m limit and control exception are unchanged. Measure it on the committed map at initialization and each step. Figures without that field are marked as snapshots only. No change to the terrain or solver.
[Results](planet-layer/journal/264_2026-12-13_pass-203.md).

### Pass 204 · Where collision deposits land

Keep the existing collision return. Overlap and surviving-only overlap both conserve the input but increase the worst assignment. No new parameter. Maps share one height scale, preserve solved sea level and include both landscape readings.
[Results](planet-layer/journal/265_2026-12-13_pass-204.md).

### Pass 207 · When collision thickens the thermal root

`collision_lithosphere='thicken'` remains the default. The experimental
`'material'` uses the same pure-shear law and maximum thermal thickness
once per receiving continental plate site. It uses the accepted collision
volume divided by that site's area. Apply the thickness ratio to the
surviving positive substrate, honour thermal resets, and expose the
thermal correction and rock together on the next composition. A deposit
spent entirely replacing a cut has no earlier substrate to strain.
No new fitted constants. The replay-only erosion callback and alternative
initial sediment assumptions leave the normal runs unchanged.
[Collision and lowland tests](planet-layer/journal/268_2026-12-14_pass-207.md)
and [separate mantle study](planet-layer/journal/269_2026-12-14_mantle-process.md).

[Pass 216](planet-layer/journal/278_2026-12-15_pass-216.md) uses published global sea
curves to infer ground changes in Earth maps. The simulator retains its solved sea
and fixed water. No new parameter or change to measured constants.

[Pass 217](planet-layer/journal/279_2026-12-15_pass-217.md) traces recorded
merger transfers. The 250 km comparison marks discrepancies only and never
selects a donor or changes the simulation.

[Pass 218](planet-layer/journal/280_2026-12-15_pass-218.md) pairs the map and
distance references. No fitted rotation or change to solver settings.

[Pass 219](planet-layer/journal/281_2026-12-15_pass-219.md) uses Cao's original time intervals and land-over-shallow-marine drawing order. Also checks ICS2016 dates and overlap exclusion. No simulation input, fitted alignment or sea-level parameter changed.

[Pass 220](planet-layer/journal/282_2026-12-15_pass-220.md) checks the final PANALESIS elevations at zero, with 25 m sensitivity on both sides. The published Airy correction is used only for diagnosing the repeated values. No simulation setting changed.

[Pass 221](planet-layer/journal/283_2026-12-15_pass-221.md) uses a 5 km motion mismatch per 1 Myr step for event detection, with 10 and 20 km checks. Half a cell sets the experimental switch and persistence margins. No default parameter changed.

[Pass 222](planet-layer/journal/284_2026-12-15_pass-222.md) retains the half-cell switch and persistence margins from pass 221 for the 85 Ma replay. The 250 and 1,000 km thresholds classify results only. No default parameter changed.

[Pass 223](planet-layer/journal/285_2026-12-15_pass-223.md) adopts `--network-rule persist` for prescribed Earth only. It uses half the local square root of cell area per one-Myr step as a numerical resolution margin. Retain `--network-rule nearest` for comparison. This changes the reconstruction driver only. Earth Start, water and solver parameters are unchanged.

[Pass 224](planet-layer/journal/286_2026-12-15_pass-224.md) uses a diagnostic 50 m drop over five Myr with a falling majority, sensitivity at 25 and 100 m and a 25 m reversal threshold. No simulation parameters changed. The continuous water calculation was a frozen surface control.

[Pass 225](planet-layer/journal/287_2026-12-15_pass-225.md) uses a 200 m depth diagnostic and geographic subsets for comparison only. The NOAA Miller and EarthByte Haq curves do not enter the simulation. No settings changed.

[Pass 226](planet-layer/journal/288_2026-12-15_pass-226.md) computes signed surface displacement with two Earth sea-level scenarios, including modern zero by definition. No model settings changed.

[Pass 227](planet-layer/journal/289_2026-12-15_pass-227.md) varies only `mantle_water_rule` in the evolving 42 Ma replay. The mantle-only test advances existing parcels without further supply. The 100 m one-Myr jump count is diagnostic. No defaults changed.

[Pass 228](planet-layer/journal/290_2026-12-15_pass-228.md) tests `mantle_water_rule=continuous` against `lagged` for the full 250 Myr of prescribed motion. Both use the pass 211 physical initial terrain, independent motion domains, material crossing and persistent velocity assignment. No production parameters changed.

[Pass 229](planet-layer/journal/291_2026-12-15_pass-229.md) reads the default physical slab response and the existing hotspot amplitude, radius and expiration dates. It compares the same signed height intervals under both pass 228 rules. No parameter changed.

[Pass 230](planet-layer/journal/292_2026-12-15_pass-230.md) adds `mantle_interface`. Generated worlds and standalone Earth Start retain `open`. [Pass 231](planet-layer/journal/293_2026-12-16_pass-231.md) makes `flow_power=physical,mantle_interface=partial` standard on both sides of Earth Motion. The `partial` option solves for a counteracting density sheet at 660 km that leaves one third of the open radial velocity, following [Čadek and Fleitout (2003)](https://doi.org/10.1046/j.1365-246X.2003.01859.x). The sheet affects gravity, stress and velocity. Slab transit speed, subducted mass and water stay under their existing rules. Use `flow_power=physical` to avoid spectral scaling. Independent geoid agreement deteriorates.

[Pass 270](planet-layer/journal/333_2026-12-18_pass-270.md) tests the 95 km GDH1 thickness as a transported rock inventory. The audit compresses it from 3,300 kg/m³ to local PREM density. The separate constant-volume test displaces the full column at 660 km and supplies 15 TW net at the core. These are diagnostic assumptions. No production setting changed.

[Pass 271](planet-layer/journal/334_2026-12-18_pass-271.md) tests an initially uniform 300 km basal layer with a 24.9 kg/m³ density excess from [case 9 of the GJI study](https://doi.org/10.1093/gji/ggae231). A separate spin-up repeats the oldest available 250 Myr block once or twice. Both remain diagnostic.

[Pass 272](planet-layer/journal/335_2026-12-18_pass-272.md) compares minmod, monotonized central and Superbee at an outgoing Courant limit of 0.45. The 70 Ma release, 20 Myr delay and 1,600 km inland release are passive sensitivity tests of two published model scenarios. No change to the 58° dip, mantle defaults or prescribed payments.

[Pass 273](planet-layer/journal/336_2026-12-18_pass-273.md) compares 170–190 Ma and 100–130 Ma trench locations in Müller 2019, Müller 2022 and [Seton 2012](https://zenodo.org/records/10596050). These windows describe the comparison. Thermal labels partition the original cell transfers. The sinking speed, slab dip and reconstruction inputs to the simulations remain fixed.
