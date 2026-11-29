### Thick-root Moho data: South America and Tibet (28 Nov; the user's downloads, closing journal 172's gap)

Astra found the first five datasets (journal 171) covered 1.5% of Earth's land on 55–80 km crust (journal 172). The
user downloaded two more, into `data/moho/` (not tracked), recorded in `planet_earth.manifest` with checksums:

- **South America, Rivadeneyra-Vera et al. 2019** (`moho/sam_rivadeneyra2019/`, Zenodo 2604359). All five files match
  the md5s Zenodo lists. Contents: the point compilations (Assumpção et al. 2013's statistics, the 2013–2018 additions,
  the 2018–2019 additions), the authors' own new stations, and their interpolated Moho map. The list of events was not
  taken. Each point gives ID, longitude, latitude, station elevation (m), H and its uncertainty (km), some with Vp/Vs.
  H is read as thickness below the station (receiver functions, refraction picks referred to the station). 1,568
  points in all, 354 of them at 55 km or deeper.
- **Continental China, He et al. 2014** (`moho/Tibet_He2014/`, GJI 199:1910 supplementary data). Table S2 holds 797
  stations (latitude, longitude, Moho, Vp/Vs; 89 at 55 km or deeper, centred near 33.6° N, 92° E). Table S3 is a 0.5°
  map (3,852 cells, 898 at 55 km or deeper).

`precheck-p122-moho/moho_on_grid.py` now also writes `sam_pts` (with an inverse-variance weighted mean `sam_pts_w` and
the stations' mean elevation `sam_pts_elev`), `sam_grid`, `china_pts` and `china_grid`. Journal 172 asked for each
point's uncertainty to be kept, so the AusMoho points also gain an inverse-variance weighted mean (`ausmoho_pts_w`).

#### Coverage and agreement (Earth's continental land, ice out, CRUST1.0 crystalline bins as in p5c)

| bin | land area | covered by the first five | by South America + China | all |
|---|---:|---:|---:|---:|
| 30–45 km | 106.2 Mkm² | 36.1% (Astra's figure, reproduced) | 12.6% | 48.7% |
| 55–80 km | 3.4 Mkm² | 1.5% | 62.1% | 63.6% |

| source | land nodes | r with CRUST1.0 (total) | mean difference, sd (km) |
|---|---:|---:|---:|
| South America points | 826 | 0.87 | +1.0, 6.1 |
| South America map | 6,037 | 0.76 | +0.3, 4.9 |
| China stations | 701 | 0.87 | −1.9, 5.3 |
| China map | 3,747 | 0.94 | −0.2, 4.6 |

Read with care:
- The China map tracks CRUST1.0 closely (r 0.94), so its stations are the stronger test.
- Most of the thick-root coverage comes from the two interpolated maps. The measured points give 354 Andean and 89
  Tibetan picks at 55 km or deeper.
- The reference level is better documented here than for the USGS grids: the South America points carry station
  elevations.

With this, Astra's condition for using the plateau result (independent, datum-documented coverage of broad 55–80 km
roots) is met in part. Pass 122's rule should say how much of the thick-root reading rests on points against maps.
