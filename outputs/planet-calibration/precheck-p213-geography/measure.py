"""Separate coordinate disagreement, continental coverage and dry land in the pass 211 viewer."""
import csv
import sys
from pathlib import Path

import h5py
import numpy as np

from planet_grid.fields import equirect_nodes
from planet_grid.paths import DATA, OUTPUTS
from planet_reviews.atlas_terrain import reduce_grid, weights
from scripts.earth_drift import AGES

sys.path.insert(0, str(Path(__file__).resolve().parent.parent/'precheck-p208-frame'))
from check import SITES, matrix, reconstruction, ATLAS, CubeSphere, pg, sample, read_earth

OUT = OUTPUTS/'earth-geography-213'
RUN = OUTPUTS/'earth-response-211'
MODES = ('measured','bounded','physical')


def mask(g, age):
    name = 'Muller_etal_2019_Tectonics_v2.0_netCDF'
    with h5py.File(DATA/'Muller2019'/name/name/f'Muller_etal_2019_Tectonics_v2.0_AgeGrid-{age}.nc') as f:
        def index(k, coord):
            axis = f[k][:]
            return np.rint((coord-axis[0])/(axis[1]-axis[0])).astype(int)
        y = index('lat', np.degrees(np.arcsin(g.xyz[:, 2])))
        x = index('lon', np.degrees(np.arctan2(g.xyz[:, 1],g.xyz[:, 0])))
        return np.isnan(f['z'][:][y, x])


def dice(a, b, w):
    return 200*w[a & b].sum()/(w[a].sum()+w[b].sum())


def angle(r):
    return np.degrees(np.arccos(np.clip((np.trace(r)-1)/2, -1, 1)))


def km(x, y, g):
    return np.arccos(np.clip(x@y, -1, 1))*g.radius/1000


def save(name, rows):
    with (OUT/name).open('w', newline='') as f:
        out = csv.DictWriter(f, fieldnames=rows[0])
        out.writeheader()
        out.writerows(rows)


def run():
    OUT.mkdir(exist_ok=True)
    g = CubeSphere(217)
    idx = equirect_nodes(g, 720)
    m, _ = reconstruction()
    p = pg.RotationModel(str(ATLAS/'PALEOMAP_PlateModel.rot'))
    x, y = np.radians(np.meshgrid(np.arange(-179.5,180.), np.arange(89.5,-90.,-1)))
    points = np.stack([np.cos(y)*np.cos(x), np.cos(y)*np.sin(x), np.sin(y)], -1).reshape(-1, 3)
    a = np.broadcast_to(weights(180), y.shape)
    a = a/a.sum()*g.area.sum()/1e12
    positions, rows = [], []
    for t in AGES:
        r = matrix(p,701,t)@matrix(m,701,t).T
        errors = []
        for k, ll in SITES.items():
            point = pg.PointOnSphere(*ll).to_xyz()
            v, u = matrix(m,k,t)@point, matrix(p,k,t)@point
            dist, residual = km(v,u,g), km(r@v,u,g)
            errors.append((dist,residual))
            positions.append(dict(age=t, plate=k, separation_km=dist, aligned_km=residual,
                                  m_lat=np.degrees(np.arcsin(v[2])),m_lon=np.degrees(np.arctan2(v[1],v[0])),
                                  p_lat=np.degrees(np.arcsin(u[2])),p_lon=np.degrees(np.arctan2(u[1],u[0]))))
        raw = read_earth(t)
        def rotate(q):
            return sample(raw, points@q.T).reshape(raw.shape) if t else raw.copy()
        aligned, inverse = rotate(r), rotate(r.T)
        original = mask(g,t)
        footprint = reduce_grid(original[idx],4) >= .5
        fields = dict(raw=raw, aligned=aligned, footprint=footprint)
        for mode in MODES:
            with np.load(RUN/mode/f'forced/{t:03}.npz') as f:
                assert f['time_myr'] == -t
                c = f['continental'].astype(bool)
                z = reduce_grid(f['elevation_m'][idx],4)
            if t == 250:
                np.testing.assert_array_equal(original,c)
            cont = reduce_grid(c[idx],4) >= .5
            fields[mode] = z
            fields[mode+'_c'] = cont
            dry = z>0
            row = dict(age=t, mode=mode, rotation=angle(r), separation_km=np.median(errors,axis=0)[0],
                       residual_km=np.median(errors,axis=0)[1], crust=dice(original,c,g.area),
                       ref_covered=100*g.area[c & original].sum()/g.area[original].sum(),
                       sim_supported=100*g.area[c & original].sum()/g.area[c].sum(),
                       dry_mkm2=a[dry].sum())
            for key, atlas in [('raw',raw), ('aligned',aligned), ('inverse',inverse)]:
                ref = atlas>0
                row[key] = dice(dry,ref,a)
                row[key+'_land'] = a[ref].sum()
                row[key+'_over_ocean'] = a[ref & ~cont].sum()
                row[key+'_over_dated'] = a[ref & ~footprint].sum()
                row[key+'_wet_cont'] = a[ref & cont & ~dry].sum()
                row[key+'_wet_ocean'] = a[ref & ~cont & ~dry].sum()
                row[key+'_extra_land'] = a[~ref & dry].sum()
            rows.append(row)
        print(t,*(round(row[k],1) for k in ('rotation','separation_km','residual_km','crust','raw','aligned','inverse')),flush=True)
        np.savez_compressed(OUT/f'{t:03}.npz', **fields)
    save('positions.csv', positions)
    save('comparison.csv', rows)


if __name__ == '__main__':
    run()
