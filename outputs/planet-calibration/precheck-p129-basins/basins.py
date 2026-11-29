"""Pass 129 (journal 182): closed basins on Earth and the planet at equal spill elevation and relief. The sub-sea basin
excess (the raw reading's holes) split into placement (the planet's terrain mix), frequency (basins per unit of
comparable terrain) and depth (the share of basins whose floor reaches sea level). Static. Run from the repo root:

  .venv\\Scripts\\python.exe outputs\\planet-calibration\\precheck-p129-basins\\basins.py"""
from pathlib import Path

import numpy as np

from planet_grid.sphere_graph import CubeSphere
from planet_landscape import graph_landscape as gl
from planet_earth.reference import ice_mask
from planet_tectonics.graphops import components

ARM = Path('outputs/planet-calibration/sweep-20261129-132032/isolated_hidden-keep')
g = CubeSphere(217); a = g.area
nb = g.nbr.copy(); bad = nb < 0
nb[bad] = np.broadcast_to(np.arange(g.size)[:, None], nb.shape)[bad]
EBINS = np.array([-200., 0., 50., 100., 200., 500., 1000., 1e9])


def smooth(z):
    return (z+z[nb].sum(1))/(1+nb.shape[1])


def relief(z):
    hi = np.maximum(z, z[nb].max(1)); lo = np.minimum(z, z[nb].min(1))
    return np.maximum(hi, hi[nb].max(1))-np.minimum(lo, lo[nb].min(1))


def basins(z, valid):
    ocean = gl.connected_ocean(z, z < -1500., g.nbr)
    zf = np.where(ocean, z, gl.priority_flood(z, ocean, np.zeros(g.size, bool), g.nbr, 0.))
    side = ~ocean & valid & (z > -200)
    dep = side & (zf-z > 1.)
    lab = components(dep, g.nbr)
    n = int(lab.max()+1) if (lab >= 0).any() else 0
    idx = np.flatnonzero(lab >= 0); L = lab[idx]
    size = np.bincount(L, minlength=n)
    zl = z[idx]
    o = np.lexsort((zl, L))                                # per basin, its lowest node first
    first = o[np.r_[0, np.flatnonzero(np.diff(L[o]))+1]] if n else np.array([], int)
    floor_node = idx[first]
    spill = np.full(n, -np.inf); np.maximum.at(spill, L, zf[idx])
    rel = relief(z)
    return {'side': side, 'zf': zf, 'rel': rel, 'n': n, 'size': size, 'floor': z[floor_node], 'spill': spill,
            'frel': rel[floor_node], 'depth': spill-z[floor_node], 'area_side': float(a[side].sum())}


def strata(spill_or_zf, rel, terc):
    eb = np.clip(np.searchsorted(EBINS, spill_or_zf, side='right')-1, 0, len(EBINS)-2)
    rb = np.searchsorted(terc, rel, side='right')
    return eb*3+rb


NS = (len(EBINS)-1)*3


def table(B, terc):
    """Per stratum: terrain nodes (by filled surface and relief), basins, sub-sea basins."""
    side = B['side']
    st_t = strata(B['zf'][side], B['rel'][side], terc)
    terr = np.bincount(st_t, minlength=NS).astype(float)
    st_b = strata(B['spill'], B['frel'], terc)
    nbas = np.bincount(st_b, minlength=NS).astype(float)
    nsub = np.bincount(st_b, weights=(B['floor'] <= 0).astype(float), minlength=NS)
    return terr, nbas, nsub, st_b


def run(label, smoothing):
    zE = np.load('outputs/planet-reference/earth-n217.npz')['elevation_m'].astype(float)
    if smoothing:
        zE = smooth(smooth(zE))
    E = basins(zE, ~ice_mask(g))
    terc = np.quantile(E['rel'][E['side']], [1/3, 2/3])
    tE, bE, sE, stE = table(E, terc)
    freq = np.where(tE > 0, bE/np.maximum(tE, 1), 0.)
    # Earth's sub-sea share per stratum; where Earth has no basin, the spill bin's share over all relief, then overall
    sub = np.full(NS, np.nan); m = bE > 0; sub[m] = sE[m]/bE[m]
    for eb in range(len(EBINS)-1):
        s3 = slice(eb*3, eb*3+3)
        tot = bE[s3].sum()
        fill = sE[s3].sum()/tot if tot else sE.sum()/bE.sum()
        sub[s3] = np.where(np.isnan(sub[s3]), fill, sub[s3])
    NE = sE.sum()
    print(f'\n=== {label} ===')
    print(f"Earth: {E['n']} basins ({E['n']/E['area_side']*1e12:.0f} per Mkm2 of land side), sub-sea {int(NE)}, "
          f"one-cell {np.mean(E['size'] == 1):.2f} of all / {np.mean(E['size'][E['floor'] <= 0] == 1) if NE else 0:.2f} of "
          f"sub-sea, median depth {np.median(E['depth']):.0f} m; relief terciles {terc[0]:.0f} / {terc[1]:.0f} m")
    rows = []
    print('seed | basins (per Mkm2) | sub-sea N_P | N_X (placement) | N_Y | shares: placement / frequency / depth | '
          'one-cell of all; of sub-sea | median depth m; matched')
    for sd in sorted(ARM.glob('seed*')):
        z = np.load(sd/'snapshots'/'t+0000.0.npz')['elevation_m'].astype(float)
        if smoothing:
            z = smooth(smooth(z))
        B = basins(z, np.ones(g.size, bool))
        tP, bP, sP, stP = table(B, terc)
        NP = sP.sum(); NX = (tP*freq*sub).sum(); NY = (bP*sub).sum()
        ex = NP-NE
        sh = ((NX-NE)/ex, (NY-NX)/ex, (NP-NY)/ex) if ex else (np.nan,)*3
        # matched one-cell share and depth: planet basins reweighted to Earth's basin mix over strata
        wts = np.where(bP[stP] > 0, bE[stP]/np.maximum(bP[stP], 1), 0.)
        one_m = float((wts*(B['size'] == 1)).sum()/max(wts.sum(), 1e-12))
        o = np.argsort(B['depth']); cw = np.cumsum(wts[o]); dmed = float(B['depth'][o][np.searchsorted(cw, .5*cw[-1])]) if cw[-1] > 0 else np.nan
        print(f"{sd.name} | {B['n']} ({B['n']/B['area_side']*1e12:.0f}) | {int(NP)} | {NX:.0f} | {NY:.0f} | "
              f"{sh[0]:+.2f} / {sh[1]:+.2f} / {sh[2]:+.2f} | {np.mean(B['size'] == 1):.2f}; "
              f"{np.mean(B['size'][B['floor'] <= 0] == 1) if NP else 0:.2f} | {np.median(B['depth']):.0f}; {dmed:.0f} "
              f"(matched one-cell {one_m:.2f})")
        rows.append((NP, NX, NY, sh))
    NPs = np.array([r[0] for r in rows]); NXs = np.array([r[1] for r in rows]); NYs = np.array([r[2] for r in rows])
    ex = NPs.sum()-6*NE
    pooled = ((NXs.sum()-6*NE)/ex, (NYs.sum()-NXs.sum())/ex, (NPs.sum()-NYs.sum())/ex)
    print(f'pooled shares: placement {pooled[0]:+.2f} / frequency {pooled[1]:+.2f} / depth {pooled[2]:+.2f}')
    sh0 = np.array([r[3][0] for r in rows])
    return pooled, sh0


pooled, sh0 = run('raw surfaces (the deciding reading)', False)
if pooled[0] >= .5 and (sh0 >= .4).sum() >= 5:
    call = 'placement explains it'
elif pooled[0] <= .25 and (sh0 <= .4).sum() >= 5:
    call = 'a terrain defect'
else:
    call = 'part'
print(f'rule: "{call}" (placement share >= 0.4 on {(sh0 >= .4).sum()} of 6, <= 0.4 on {(sh0 <= .4).sum()} of 6)')
run('after two passes of the neighbour mean on both surfaces (reported)', True)

# post hoc (added after the call; reported, not deciding): how far the sub-sea basins' floors lie from the open sea
print('\npost hoc: distance of sub-sea basin floors from the connected ocean, km: median / share within 100 km / 300 km')


def dist_sub(z, valid):
    B = basins(z, valid)
    ocean = gl.connected_ocean(z, z < -1500., g.nbr)
    d = gl.distance_to(ocean, g.nbr, g.dist, 5000e3)/1e3
    lab = components(B['side'] & (B['zf']-z > 1.), g.nbr)
    idx = np.flatnonzero(lab >= 0); L = lab[idx]
    o = np.lexsort((z[idx], L)); first = o[np.r_[0, np.flatnonzero(np.diff(L[o]))+1]]
    fl = idx[first]; sub = z[fl] <= 0
    dd = d[fl[sub]]
    return f'{np.median(dd):.0f} / {np.mean(dd <= 100):.2f} / {np.mean(dd <= 300):.2f} ({sub.sum()} basins)'


print('  Earth: ' + dist_sub(np.load('outputs/planet-reference/earth-n217.npz')['elevation_m'].astype(float), ~ice_mask(g)))
for sd in sorted(ARM.glob('seed*')):
    print(f'  {sd.name}: ' + dist_sub(np.load(sd/'snapshots'/'t+0000.0.npz')['elevation_m'].astype(float), np.ones(g.size, bool)))
