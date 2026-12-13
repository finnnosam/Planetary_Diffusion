"""Sample the same offshore terrain and inland slab profiles on two Pacific margins."""
from pathlib import Path
import sys

import numpy as np
import pygplates as pg

from planet_earth.bird import lonlat, read_dbf, xyz_from_lonlat
from planet_earth.seafloor_age import read_grid
from planet_grid.paths import DATA, OUTPUTS

sys.path.insert(0, str(Path(__file__).resolve().parent.parent/'precheck-p188-depth'))
from depths import surface

OUT = OUTPUTS/'earth-incoming-189'
R = 6371.


def normalize(a):
    return a/np.linalg.norm(a, axis=-1, keepdims=True)


def margin(key):
    table = read_dbf(DATA/'tectonicplates-master'/'PB2002_steps.dbf')
    a, b = (xyz_from_lonlat(table[s+'LONG'], table[s+'LAT']) for s in ['START', 'FINAL'])
    x = normalize(a+b)
    lon, lat = lonlat(x)
    plate = table['PLATEBOUND']
    if key == 'sam':
        mask = np.isin(plate, ['NZ\\AP', 'NZ\\SA', 'NZ\\ND', 'ND/NZ']) & (lat >= -40) & (lat <= 5)
        order = lat
    else:
        mask = np.isin(plate, ['CO\\NA', 'CO\\PM', 'CA/CO'])
        order = lon
    j = np.flatnonzero(mask & (table['STEPCLASS'] == 'SUB'))
    j = j[np.argsort(order[j])]
    # Great-circle cross product points to the left, '/' means left side overrides.
    sign = np.where(np.char.find(plate[j], '/') >= 0, 1, -1)
    normal = sign[:, None]*normalize(np.cross(a[j], b[j]))
    bearing = np.radians(table['VELOCITYAZ'][j]-table['AZIMUTHCEN'][j])
    assert np.all(np.sin(bearing) > 0) and np.all(table['VELOCITYDI'][j] < 0)
    assert np.max(np.abs((normal*x[j]).sum(1))) < 1.e-10
    return dict(x=x[j], normal=normal, length=table['STEPLENGTH'][j],
                speed=-table['VELOCITYDI'][j], step=table['SEQNUM'][j], lat=lat[j], lon=lon[j])


def offsets(x, normal, distances):
    a = np.asarray(distances)[None, :, None]/R
    return x[:, None]*np.cos(a) + normal[:, None]*np.sin(a)


def ages(xyz):
    grid, y, x = read_grid(step=1)
    lon, lat = lonlat(xyz.reshape(-1, 3))
    i = np.rint((lat-y[0])/(y[1]-y[0])).astype(int)
    j = np.rint((lon-x[0])/(x[1]-x[0])).astype(int) % len(x)
    assert np.max(abs(lat-y[i])) < .017 and np.max(abs(lon-x[j])) < .017
    return grid[i, j].reshape(xyz.shape[:-1])


def relief(layer, xyz):
    polygons = pg.FeatureCollection(str(DATA/'BlueHabitats'/f'{layer}.shp'))
    flat = xyz.reshape(-1, 3)
    points = [pg.PointOnSphere(*row) for row in flat]
    hits = np.zeros(len(points), bool)
    for f in polygons:
        for p in f.get_all_geometries():
            # A cap containing a polygon narrower than a hemisphere contains its interior.
            assert isinstance(p, pg.PolygonOnSphere)
            v = p.to_xyz_array()
            center = normalize(v.mean(0))
            limit = np.min(v@center)
            test = np.flatnonzero(flat@center >= limit-1.e-10) if limit > 0 else range(len(flat))
            for i in test:
                hits[i] |= p.is_point_in_polygon(points[i])
    # Validate the cap optimization against direct tests at a subset of locations.
    for i in range(0, len(points), 257):
        assert hits[i] == any(p.is_point_in_polygon(points[i]) for f in polygons for p in f.get_all_geometries())
    return hits.reshape(xyz.shape[:-1])


def sample(key):
    t = margin(key)
    offshore = offsets(t['x'], t['normal'], -np.arange(100, 301, 10))
    age = ages(offshore)
    valid = np.isfinite(age)
    count = valid.sum(1)
    enough = count >= 11
    t['age'] = np.full(len(age), np.nan)
    t['age'][enough] = np.nanmedian(age[enough], axis=1)
    ridge, plateau = (relief(k, offshore) for k in ('Ridges', 'Plateaus'))
    for name, flag in [('ridge', ridge), ('plateau', plateau), ('relief', ridge | plateau)]:
        t[name] = np.where(enough, (flag & valid).sum(1)/np.maximum(1, count), np.nan)
    t['profile'] = surface(key, offsets(t['x'], t['normal'], [50, 150, 300, 350, 400]))
    print(key, 'steps, km, age coverage', len(age), t['length'].sum(), enough.sum())
    print('Depth profile medians', np.nanmedian(t['profile'][:, :, 0], axis=0))
    print('Ridge / plateau transects', (t['ridge'] > 0).sum(), (t['plateau'] > 0).sum())
    assert np.nanmedian(t['profile'][:, 2, 0]-t['profile'][:, 0, 0]) > 0
    np.savez_compressed(OUT/f'{key}.npz', **t)
    return t


if __name__ == '__main__':
    OUT.mkdir(exist_ok=True)
    for region in ('sam', 'cam'):
        sample(region)
