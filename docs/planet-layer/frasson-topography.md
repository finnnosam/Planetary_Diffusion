# Frasson surface topography in `data/frasson-topography/`

**Use these simulations for qualitative comparisons of plate and ridge patterns.**
Their absolute elevations, coastlines and exposed land fractions are unreliable
as Earth calibration targets. The raw height zero has no supplied ocean volume.
Using it as sea level exposes much of the present-day Mid-Atlantic Ridge in MF0.

[Frasson et al. (2024), figures 2 and 3](https://se.copernicus.org/articles/15/617/2024/se-15-617-2024.html#section3)
show snapshots from two mantle convection models. The local subset of the
[Zenodo archive](https://doi.org/10.5281/zenodo.10868304) contains 178 original
`topo_*.h5` files under two directories. The project's separate
`data/historical_geoid/` folder holds geoid fields from the same study.

| Directory | Contents | Time and coordinates |
| --- | --- | --- |
| `MF0/` | 132 CitcomS maps driven by reconstructed plate motions | 1,000 Ma to today. Latitudes run south to north. The comparison viewer shifts longitude by 180° for its Atlantic view. Ancient plate positions can still differ from PALEOMAP. |
| `MC0/` | 46 StagYY maps of a planet with self-organizing plates | 828 Myr before the end of the simulation to its final state. Latitudes run north to south. MC dates have no corresponding Earth age. |

## How to interpret the waterline

The HDF5 `data` array holds heights in metres relative to each model's datum.
The [comparison viewer](../../outputs/earth-topography-comparison/index.html)
uses [the project solver](../../packages/planet-tectonics/src/planet_tectonics/isostasy.py)
with Earth's radius and the [fixed water inventory](../../packages/planet-tectonics/src/planet_tectonics/params.py)
of 1.335 billion km³. It solves independently for each native grid using
spherical cell areas, then subtracts that level before averaging to 1° and
applying the Earth atlas colors. The source files remain unchanged.

The waterlines at time zero are **+1,218 m for MF0** and **+2,585 m for MC0**.
These are project estimates for those snapshots only. A waterline shift leaves
the model's vertical relief unchanged. For example, the area-weighted median
height of exposed terrain on the modern 1° MF0 map is still about 2.9 km,
compared with about 0.38 km in the project's ETOPO 2022 surface grid at 1°.
Applying Earth's water inventory to MC0 is a comparison assumption.

## Local data checks

The data and viewer folders are ignored by Git. See the local
[data README](../../data/frasson-topography/README.txt) for sampling intervals,
[manifest](../../data/frasson-topography/snapshots.json) for checksums and
[viewer notes](../../outputs/earth-topography-comparison/README.txt) for rebuild steps.
Use the manifest for file selection. The archive's `topo_0830.h5` is in
`excluded/` because it reports −343 Myr and heat flux units of mW/m².
