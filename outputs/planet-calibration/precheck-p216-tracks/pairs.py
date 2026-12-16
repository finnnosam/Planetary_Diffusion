"""Use one set of site IDs for both displayed references and their statistics."""
import numpy as np

from collect import CACHE
from reference import AGES
from tracks import distance
from planet_grid.fields import equirect_nodes
from planet_grid.paths import DATA
from planet_grid.sphere_graph import CubeSphere
from planet_reviews.atlas_terrain import grid, reduce_grid
from planet_reviews.geography import wmedian


def footprints():
    """As in pass 213, undated seafloor is a proxy for the continental footprint."""
    import h5py

    g = CubeSphere(217)
    idx = equirect_nodes(g,720)
    name = 'Muller_etal_2019_Tectonics_v2.0_netCDF'
    x = np.degrees(np.arctan2(g.xyz[:,1],g.xyz[:,0]))
    y = np.degrees(np.arcsin(g.xyz[:,2]))
    for age in AGES:
        with h5py.File(DATA/'Muller2019'/name/name/f'Muller_etal_2019_Tectonics_v2.0_AgeGrid-{age}.nc') as f:
            def index(key,values):
                axis = f[key][:]
                return np.rint((values-axis[0])/(axis[1]-axis[0])).astype(int)
            ref = np.isnan(f['z'][:][index('lat',y),index('lon',x)])
        with np.load(CACHE/f'{age:03}.npz') as f:
            sim = np.unpackbits(f['cont'])[:g.size]
        yield [reduce_grid(a[idx],4)>=.5 for a in (ref,sim)]


def compare(cells,masks,atlas,muller,sim,flags,with_previous):
    w = grid(180).area[cells]
    gaps = np.stack([distance(x,sim) for x in (atlas,muller)],axis=-1)
    common = np.isfinite(gaps).all(-1)
    rows = []
    for i,t in enumerate(AGES):
        for name,mask in masks.items():
            for previous in range(1+int(with_previous)):
                sel = mask & common[i]
                if previous:
                    sel &= (flags[i]&256)!=0
                area = w[sel]
                r = dict(age=int(t),region=name,previous=previous,sites=int(sel.sum()),
                         coverage=100*area.sum()/w[mask].sum())
                for k,label in enumerate(['atlas','muller']):
                    v = gaps[i,sel,k]
                    r[label+'_mean'] = float(np.average(v,weights=area)) if v.size else None
                    r[label+'_median'] = float(wmedian(v,area)) if v.size else None
                    r[label+'_over250'] = float(100*area[v>250].sum()/area.sum()) if v.size else None
                rows.append(r)
    return rows,gaps
