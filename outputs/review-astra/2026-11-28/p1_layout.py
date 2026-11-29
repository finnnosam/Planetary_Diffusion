"""Review probe 1 (28 Nov): where the land is. Land-mass sizes, continental dispersion, ocean width (distance of ocean
to land), elevation by distance from the coast, against Earth (ETOPO n = 217, ice regions out of counts).
  .venv\Scripts\python.exe outputs\review-astra\2026-11-28\p1_layout.py [arm folder]"""
import sys
from pathlib import Path
import numpy as np
from planet_grid.sphere_graph import CubeSphere
from planet_landscape import graph_landscape as gl
from planet_tectonics.graphops import components
from planet_earth.reference import ice_mask

ARM = Path(sys.argv[1] if len(sys.argv) > 1 else 'outputs/planet-calibration/sweep-20261128-125543/therm_read-nearest')
g = CubeSphere(217); a = g.area; A = a.sum()
ice = ice_mask(g)
ez = np.load('outputs/planet-reference/earth-n217.npz')['elevation_m'].astype(float)


def read(z, valid, cont=None):
    land = z > 0
    out = {}
    lab = components(land, g.nbr)
    sizes = np.sort(np.bincount(lab[land], weights=a[land]))[::-1]/1e12      # Mkm^2 (ice counted as land on Earth)
    tot = sizes.sum()
    out['n_mass_ge1'] = int((sizes >= 1).sum())
    out['n_mass_ge5'] = int((sizes >= 5).sum())
    out['top1_share'] = sizes[0]/tot; out['top3_share'] = sizes[:3].sum()/tot
    out['top5'] = ' '.join(f'{s:.0f}' for s in sizes[:6])
    # dispersion: mean resultant length of land area (1 = one point, 0 = spread evenly)
    v = (g.xyz[land]*a[land, None]).sum(0)/a[land].sum()
    out['R_land'] = float(np.linalg.norm(v))
    # ocean distance to land
    oc = ~land
    d = gl.distance_to(land, g.nbr, g.dist, 6000e3)
    w = a[oc & valid]; dd = d[oc & valid]
    o = np.argsort(dd); c = np.cumsum(w[o])/w.sum()
    out['ocean_d_p50_km'] = dd[o][np.searchsorted(c, .5)]/1e3
    out['ocean_d_p90_km'] = dd[o][np.searchsorted(c, .9)]/1e3
    out['ocean_within300'] = float(w[dd <= 300e3].sum()/w.sum())
    # elevation of land by distance from the sea (distance to nearest water)
    dl = gl.distance_to(oc, g.nbr, g.dist, 3000e3)
    L = land & valid
    for lo, hi in ((0, 150e3), (150e3, 400e3), (400e3, 800e3), (800e3, 1500e3), (1500e3, 9e9)):
        m = L & (dl >= lo) & (dl < hi)
        sh = a[m].sum()/a[L].sum()
        zz = z[m]
        out[f'z{int(lo/1e3)}'] = (sh, np.percentile(zz, 25) if m.any() else np.nan, np.median(zz) if m.any() else np.nan,
                                  np.mean(zz < 200) if m.any() else np.nan)
    out['land_d_p50_km'] = np.median(dl[L])/1e3
    return out


def show(name, r):
    print(f"{name} | masses>=1Mkm2 {r['n_mass_ge1']} >=5 {r['n_mass_ge5']} | top1 {r['top1_share']:.2f} top3 {r['top3_share']:.2f} | sizes {r['top5']} | R {r['R_land']:.2f} | ocean dist p50 {r['ocean_d_p50_km']:.0f} p90 {r['ocean_d_p90_km']:.0f} km, within300 {r['ocean_within300']:.2f} | land dist p50 {r['land_d_p50_km']:.0f} km")
    print('    by distance from water: share, p25, p50, share<200m: ' + ' | '.join(
        f"{k[1:]}+ km {v[0]:.2f} {v[1]:.0f} {v[2]:.0f} {v[3]:.2f}" for k, v in r.items() if k.startswith('z')))


# Earth: Antarctica and Greenland counted as land for layout (they are land masses), but excluded from height bins
er = read(ez, ~ice)
show('Earth', er)
for sd in sorted(ARM.glob('seed*')):
    for t in ('t-0250.0', 't-0100.0', 't+0000.0'):
        f = sd/'snapshots'/f'{t}.npz'
        if not f.exists():
            continue
        z = np.load(f)['elevation_m'].astype(float)
        show(f'{sd.name} {t}', read(z, np.ones(g.size, bool)))
