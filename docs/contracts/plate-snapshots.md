# Contract: plate snapshots (S2 → S4, reviews)

Written by `scripts.simulate_plates` (one run) and `scripts.sweep_plates` (several parameter combinations × seeds),
from `planet_tectonics.PlateSim.state()` and `.plate_table()`. Read by `planet_landscape.coupling` (the landscape's
uplift and load forcing over the last 30–40 Myr) and by the reviews in `planet_reviews`.

## Folder layout

```
outputs/planet-plates/<YYYYmmdd-HHMMSS>/seed<s>/          one run (scripts.simulate_plates)
outputs/planet-calibration/sweep-<YYYYmmdd-HHMMSS>/       a sweep (scripts.sweep_plates)
    sweep.json             parameters shared by every combination
    results.json           the selection rule's result ('chosen', 'chosen_dir')
    <combination>/params.json  the parameters that differ (the folder is named by them)
    <combination>/seed<s>/ one run, laid out as below
    reviews/               review printouts

seed<s>/
    stats.json             time series and present-day statistics against Earth; 'params', 'params_effective'
    index.html, maps.png, present.png
    snapshots/t<time>.npz        world fields (below), time formatted as {t:+07.1f}: t-0250.0.npz … t+0000.0.npz
    snapshots/t<time>-plates.json  the plates at that time
```

Snapshots are saved every `--save-every` Myr over the last `--save-last` Myr (default 40) and every 10 Myr before
that. `--save-every` defaults to 1 in `scripts.simulate_plates` and, from 31 Oct 2026, to 5 in `scripts.sweep_plates`
(recorded in `sweep.json` as `save_every`). The landscape needs every 1 Myr over its window: feed it from a
`simulate_plates` run, or from a sweep run with `--save-every 1`.

## `stats.json`: the series

`series` holds one entry per Myr from the start to 0 Myr (the run's summary statistics; `present` is the last entry).
From 31 Oct 2026 every entry also carries `trench_arrivals` (`planet_reviews.crust_budget.trench_arrivals` of that
step's state): `arc_facing_continent_km3_yr`, `arc_facing_ocean_km3_yr`, `sed_facing_continent_km3_yr`,
`sed_facing_ocean_km3_yr` (arc / plateau crust and sediment carried into subduction boundaries on the downgoing side,
km³/yr, node lengths) and `length_node_facing_continent_km`, `length_node_facing_ocean_km`. Readers fall back to the
1 Myr snapshots for runs without it.

## `t<time>.npz`: world fields at one time

Node vectors on `CubeSphere(217)` (282,536 nodes), except the scalars.

| Field | dtype | Unit | Meaning |
|---|---|---|---|
| `time_myr` | f8 scalar | Myr | time of the snapshot (≤ 0) |
| `plate_id` | i4 | – | owning plate (ids match `-plates.json`) |
| `continental` | bool | – | continental crust (flag; the reviews also use a label-free test on thickness) |
| `crust_thickness_m` | f4 | m | crust thickness, sediment excluded |
| `crust_age_myr` | f4 | Myr | time since the crust formed |
| `ocean_age_myr` | f4 | Myr | ocean-floor age; NaN on continental crust |
| `orogeny_age_myr` | f4 | Myr | time since the last orogeny at the node (the clock `orogen_rule` resets). A finite value is valid: 0 is an active belt (marked this step), not missing. NaN is the validity mask: no orogeny recorded at the node since the run began (crust older than the run's record, or oceanic crust) or no plate there. The plate layer erodes NaN as stable crust (time since orogeny infinite). Readers must not turn NaN into 0 (from 22 Nov 2026; until then the landscape stage did, and sent every age ≤ 0 to old rock) |
| `lithosphere_age_myr` | f4 | Myr | tectonothermal age of the continental lithosphere (C; time since its last thermal event: start age from Earth's CRUST1.0 types, reset by collision contacts, continental arcs and new continental crust, thinned by stretching); NaN on oceanic crust. Written since 1 Nov (fifty-sixth pass); it moves `elevation_m` only with PARAMS `lithosphere` 'thermal_age' (the default since 7 Nov, sixty-ninth pass; runs before carry 'none') |
| `boundary_type` | i1 | – | 0 none, 1 ridge, 2 subduction, 3 collision, 4 transform (`planet_tectonics.params`) |
| `convergence_mm_yr` | f4 | mm/yr | convergence rate across the boundary (0 off boundaries) |
| `elevation_m` | f4 | m | surface elevation relative to sea level (flexural isostasy, sediment, dynamic topography) |
| `sediment_m` | f4 | m | sediment: solid (grain) thickness with `sediment_compaction` (the default), else the layer's thickness |
| `sediment_bulk_m` | f4 | m | sediment column height with porosity (compaction) |
| `dynamic_topography_m` | f4 | m | mantle-driven surface motion, already added to `elevation_m` |
| `new_crust` | bool | – | nodes no plate covered in the last step, filled with new ocean crust |
| `sea_level_m` | f4 scalar | m | sea level on the fixed datum (fixed ocean-water volume) |
| `tectonic_thickening_m` | f4 | m | crust thickening by convergence and collision in the last step (before erosion) |

The separate `scripts.earth_forced --advect-domains` experiment writes
reduced historical snapshots. After 240 Ma, its `plate_id` identifies
the motion domain used for boundary interactions. `material_plate_id`
(i4) identifies the actual rotating grid that supplied the column.
Both are internal IDs. Standard plate snapshots keep their existing schema.

Snapshots with mantle flow carry the fields below. Historical and mantle-disabled
runs may lack them. Before pass 209 the air map could also include independent
random fields that were absent from the flow coefficients.

| Field | dtype | Unit | Meaning |
|---|---|---|---|
| `dynamic_topography_air_m` | f4 | m | air-loaded slab flow plus local hotspot swells. The default water multiplier in `dynamic_topography_m` applies only to the slab term on previously submerged nodes |
| `flow_lmax` | i4 scalar | – | spherical-harmonic truncation of the two fields below |
| `flow_topography_alm_m` | c8 | m | air-loaded slab flow as ducc0 alm (m-major, orthonormal harmonics), degrees 0..flow_lmax. Includes the selected power scaling, excludes hotspot swells |
| `flow_velocity_alm_m_yr` | c8 | m/yr | potential V of the free-slip surface velocity, v = grad_1 V (unit-sphere gradient), same layout |
| `slab_mass_young_kg` | f4 | kg | slab-record mass below the flow cut from parcels younger than 100 Myr, summed onto the node under each parcel |
| `slab_mass_by_layer_kg` | f8 | kg | slab-record mass below the cut per 50 km layer (from `flow_z_cut_km` down to 2,850 km) |
| `slab_record_kg` | f8 (3) | kg | the record's ledger: deposited, held, passed 2,850 km |
| `flow_power_raw_m2` | f8 (flow_lmax + 1) | m² | with `flow_power=measured` or `bounded`, the flow's own air-loaded power per degree before scaling or limiting to the selected share of measured power (sum over m of the squared orthonormal coefficients). Absent in both unscaled modes, `flow` and `physical` |

The fields themselves are coefficients rather than node vectors (a node vector of the velocity would add ~3 MB per
snapshot); `planet_tectonics.mantle_flow.synthesis` and `.gradient` evaluate them anywhere.

Runs made before 29 Oct 2026 also carry `extension_age_myr` and `thickening_age_myr` (from code since removed);
readers must ignore fields they do not know and must not require these two.

## `t<time>-plates.json`

A list, one entry per plate: `id`, `area_km2`, `continental_km2`, `speed_cm_yr` (at 90° from its Euler pole),
`axis` (unit Euler-pole vector, 3 floats) and `Q` (the plate's accumulated rotation, 3×3, row-major nested lists),
so a plate-fixed point p at that time sits at `Q @ p`.
