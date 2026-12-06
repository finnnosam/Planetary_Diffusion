"""Pass 149 (journal 207): Earth's rifted-margin production counted once (first readings), on the n = 217 graph.

The instrument of pass 65 (earth_rift_production.py in precheck-p65-towers; breakup.EARTH_RIFT_PRODUCTION): at each
reconstruction t (every 10 Ma), continental nodes (no paleo-age) beside floor <= 10 Myr old, > 300 km from a resolved
subduction zone. New here: each such node is moved to t + 10 Ma with the rigid plate containing it at t (pyGPlates
PlatePartitioner on Mueller et al. 2019 v2.0's resolved boundaries, stage rotation t -> t + 10 Ma) and taken to its
nearest node j; a repeat if j lay at t + 10 on floor <= 10 Myr old or within one ring of it, else a first reading.
Untraced nodes (no plate or no rotation) take the bin's traced first share.
  .venv\\Scripts\\python.exe outputs\\planet-calibration\\precheck-p149-first\\earth_first.py   (writes earth_first.json)"""
import glob
import json
import sys
from pathlib import Path

sys.path[:0] = glob.glob('packages/*/src')
import h5py
import numpy as np
import pygplates as pg

from planet_grid import fields
from planet_grid.sphere_graph import CubeSphere
from planet_landscape import graph_landscape as gl
from planet_tectonics.breakup import EARTH_RIFT_PRODUCTION

HERE = Path(__file__).parent
D = 'data/Muller2019/'
AG = D+'Muller_etal_2019_Tectonics_v2.0_netCDF/Muller_etal_2019_Tectonics_v2.0_netCDF/Muller_etal_2019_Tectonics_v2.0_AgeGrid-%d.nc'
SF = D+'Muller_etal_2019_PlateMotionModel_v2.0_Tectonics_Updated/Muller_etal_2019_PlateMotionModel_v2.0_Tectonics_Updated/SimplifiedFiles/'
rot = pg.RotationModel(SF+'Muller_etal_2019_CombinedRotations.rot')
topo = pg.FeatureCollection(SF+'Muller_etal_2019_PlateBoundaries_DeformingNetworks.gpmlz')
g = CubeSphere(217); nb = g.nbr; ok = nb >= 0; sp = float(np.sqrt(g.area.mean()))/1e3
la = np.degrees(np.arcsin(np.clip(g.xyz[:, 2], -1, 1))); lo = np.degrees(np.arctan2(g.xyz[:, 1], g.xyz[:, 0]))
SZ = pg.FeatureType.gpml_subduction_zone
TRACE = sys.argv[1] if len(sys.argv) > 1 else 'topological'
tm = pg.TopologicalModel(topo, rot)


def nbv(m):
    return np.any(np.where(ok, m[np.where(ok, nb, 0)], False), 1)


def ages(t):
    with h5py.File(AG % t) as f:
        lon = f['lon'][:]; lat = f['lat'][:]; z = f['z'][:]
    i = np.clip(np.round((la-lat[0])/(lat[1]-lat[0])).astype(int), 0, lat.size-1)
    j = np.clip(np.round((lo-lon[0])/(lon[1]-lon[0])).astype(int), 0, lon.size-1)
    a = z[i, j].astype(float)
    a[(a < 0) | (a > 1e3)] = np.nan
    return a


def resolve(t):
    rt, rs = [], []
    pg.resolve_topologies(topo, rot, rt, float(t), rs)
    pts = []
    for sec in rs:
        if sec.get_topological_section_feature().get_feature_type() != SZ:
            continue
        for sub in sec.get_shared_sub_segments():
            geom = sub.get_resolved_geometry()
            if geom is not None:
                pts += [p.to_xyz() for p in geom.to_tessellated(np.radians(.2)).get_points()]
    sz = np.zeros(g.size, bool)
    if pts:
        sz[fields.nearest_nodes(g, np.array(pts))] = True
    rigid = [r for r in rt if isinstance(r, pg.ResolvedTopologicalBoundary)]
    return sz, pg.PlatePartitioner(rigid, rot, pg.SortPartitioningPlates.by_partition_type_then_plate_area)


A = {t: ages(t) for t in range(0, 251, 10)}
rows = []
for t in range(0, 241, 10):
    a = A[t]; cont = ~np.isfinite(a); young = (~cont) & (a <= 10.)
    sz, part = resolve(t)
    near = gl.distance_to(sz, nb, g.dist, 400e3) <= 300e3 if sz.any() else np.zeros(g.size, bool)
    keep = cont & nbv(young) & ~near
    ap = A[t+10]; yp = np.isfinite(ap) & (ap <= 10.)
    zone = yp | nbv(yp)                                # floor <= 10 Myr at t + 10, or one ring from it
    ix = np.flatnonzero(keep)
    first = traced = 0
    if TRACE == 'topological' and ix.size:
        span = tm.reconstruct_geometry([tuple(v) for v in g.xyz[ix]], float(t), oldest_time=float(t+10),
                                       youngest_time=float(t), deactivate_points=None)
        back = span.get_geometry_points(float(t+10), return_inactive_points=True)
        for q in back:
            if q is None:
                continue
            j = fields.nearest_nodes(g, np.array([q.to_xyz()]))[0]
            traced += 1
            first += not zone[j]
    for i in (ix if TRACE == 'rigid' else []):
        p = pg.PointOnSphere(*g.xyz[i])
        pl = part.partition_point(p)
        if pl is None:
            continue
        r = rot.get_rotation(float(t+10), pl.get_feature().get_reconstruction_plate_id(), float(t),
                             use_identity_for_missing_plate_ids=False)
        if r is None:
            continue
        j = fields.nearest_nodes(g, np.array([(r*p).to_xyz()]))[0]
        traced += 1
        first += not zone[j]
    n = ix.size
    fs = first/traced if traced else np.nan
    Ac = g.area[cont].sum()/1e12
    rows.append({'t_ma': t, 'nodes': int(n), 'traced': int(traced), 'first_traced': int(first),
                 'all_km_myr': n*sp/10, 'first_km_myr': n*fs*sp/10 if traced else 0., 'cont_mkm2': Ac,
                 'table_km_myr': EARTH_RIFT_PRODUCTION[t//10][1]})
    r = rows[-1]
    print(f"{t:4d} Ma: all {r['all_km_myr']:6.0f} (table {r['table_km_myr']:5d}) km/Myr, traced {traced}/{n}, "
          f"first share {fs:.2f} -> first {r['first_km_myr']:6.0f} km/Myr; continent {Ac:.1f} Mkm2", flush=True)
al = np.array([r['all_km_myr'] for r in rows]); fi = np.array([r['first_km_myr'] for r in rows])
Ac = np.array([r['cont_mkm2'] for r in rows]); tab = np.array([r['table_km_myr'] for r in rows])
N = sum(r['nodes'] for r in rows); Tr = sum(r['traced'] for r in rows)
print(f"mean all {al.mean():.0f} km/Myr (table {tab.mean():.0f}, x{al.mean()/tab.mean():.3f}); first {fi.mean():.0f}; "
      f"per Mkm2: all {np.mean(al/Ac):.2f}, first {np.mean(fi/Ac):.2f}, table {np.mean(tab/Ac):.2f}; "
      f"first / table per Mkm2 {np.mean(fi/Ac)/np.mean(tab/Ac):.3f}; traced {Tr}/{N} ({Tr/N:.1%})")
(HERE/('earth_first.json' if TRACE == 'topological' else 'earth_first_rigid.json')).write_text(json.dumps(rows, indent=1))
