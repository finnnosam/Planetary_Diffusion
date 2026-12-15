"""Matched modern relief, total crust, cover and independent Moho depths."""
import argparse
import numpy as np

from planet_earth.crust1 import C1,crust1_cell,OCEANIC
from planet_grid.paths import DATA,OUTPUTS
from planet_grid.sphere_graph import CubeSphere
from planet_tectonics.lithosphere import _hoggard_on, thickness_km
from planet_tectonics.params import PARAMS
from scripts.earth_window_branch import departure
from scripts.earth_window_read import Regions
from scripts.earth_windows import OUT,ROOT,forced,reference,digest,water
from scripts.earth_event_atlas import save

REF = OUTPUTS/'planet-reference'
MODERN = OUT/'modern.npz'


def capture():
    s,h,_ = departure(1)
    h,_ = forced.drive(s,h,ROOT/'stages',1)
    st = s.state()
    assert digest(st)==reference()['0']
    water(s)
    names = ('elevation_m','crust_thickness_m','sediment_m','sediment_bulk_m','continental','lithosphere_age_myr',
             'orogeny_age_myr','dynamic_topography_m','dynamic_topography_air_m','sediment_rock_m')
    np.savez_compressed(MODERN,**{k:st[k] for k in names})


def compare(tag='control'):
    g = CubeSphere(217)
    r = Regions(g)
    i = r.paths['modern']
    cells = crust1_cell(g)[i]
    lab = _hoggard_on(g,r.y,r.x,DATA)[i]
    sed = np.loadtxt(C1/'sedthk.xyz')[:,2][cells]
    total = np.loadtxt(C1/'crsthk.xyz')[:,2][cells]
    ty = np.array([line.split() for line in (C1/'CNtype1-1.txt').read_text().splitlines() if line.strip()])
    cr = ~np.isin(ty.ravel()[cells],list(OCEANIC))
    obs = dict(np.load(REF/'moho-independent-n217.npz'))
    if tag=='control':
        d = dict(np.load(MODERN))
        bed = d['elevation_m'][i]
        thick = d['crust_thickness_m'][i]/1e3
        cover = d['sediment_bulk_m'][i]/1e3
        cont = d['continental'][i]
        age = d['lithosphere_age_myr'][i]
    else:
        d = dict(np.load(OUT/tag/'floor-000.npz'))
        bed = d['z']
        thick = d['crust']/1e3
        cover = d['bulk']/1e3
        cont = d['cont']>0
        age = d['lith_age']
    simulated = thick+cover
    fields = [('z',r.ref,bed),('total',total,simulated),('crust',total-sed,thick),('cover',sed,cover),
              ('lab',lab,thickness_km(age,PARAMS))]
    rows = []
    for name,q in r.masks.items():
        for key,y,x in fields+[(k,obs[k][i],simulated) for k in ('usgs_au','ausmoho_pts','sam_pts','sam_grid','grad_eu')]:
            ok = q & np.isfinite(y) & np.isfinite(x)
            if key in ('total','crust','cover','lab'):
                ok &= cr & cont
            if not ok.any():
                continue
            points = key.endswith('_pts')
            weights = obs[key+'_n'][i][ok] if points else r.a[ok]
            ids,index = np.unique(cells[ok],return_inverse=True)
            a = np.bincount(index,weights=weights)
            def average(v):
                return np.bincount(index,weights=v[ok]*weights)/a
            model,earth = average(x),average(y)
            w = np.cos(np.radians(89.5-ids//360)) if points else a.copy()
            w /= w.sum()
            error = model-earth
            rows.append(dict(region=name,field=key,area=r.a[ok].sum(),all_area=r.a[q].sum(),cells=len(a),
                             continental=r.a[q&cont].sum(),model=w@model,earth=w@earth,bias=w@error,mae=w@abs(error),
                             z_model=w@average(bed),z_earth=w@average(r.ref)))
    save(OUT/f'crust-{tag}.csv',rows)
    for x in rows:
        if x['region'] in ['Australia','Parana','Amazon','Europe'] and x['field']!='crust':
            print(x['region'],x['field'],x['cells'],round(x['earth'],2),round(x['model'],2),flush=True)


if __name__=='__main__':
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument('--capture',action='store_true')
    p.add_argument('--tag',default='control')
    a = p.parse_args()
    if a.capture:
        capture()
    compare(a.tag)
