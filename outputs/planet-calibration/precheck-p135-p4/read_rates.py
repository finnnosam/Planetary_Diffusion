r"""Pass 135 (journal 190 sec. 1 B): belt erosion of both arms (replay.py records) against Earth's OCTOPUS basins
(basins >= one 46 km cell; outputs/erosion-law-check/217-20261023-202816/results.json), classed by the centre node:
young orogen = Bird 2003's orogens on ETOPO land, ice regions out (pass 59's mask); thick part = CRUST1.0 crystalline
(total less sediment) >= 45 km; other land. Area-weighted means; applies journal 190's rule. Run from the repo root:

  .venv\Scripts\python.exe -B outputs\planet-calibration\precheck-p135-p4\read_rates.py"""
import json
import sys
from pathlib import Path

import numpy as np

sys.path.insert(0, 'outputs/planet-calibration/precheck-p82-stepback')
import common as C                                               # noqa: E402
from planet_earth.bird import orogen_mask                        # noqa: E402
from planet_grid import fields                                   # noqa: E402

HERE = Path(__file__).resolve().parent
BANDS = ('0-1 km', '1-2 km', '2-3 km', '>= 3 km')
BAND_EDGES = (0., 1000., 2000., 3000., np.inf)
SEEDS = range(1001, 1007)


def earth():
    g = C.graph(); e = C.earth()
    lat, lon = e['lat'], e['lon']
    ice = (lat < -60) | ((lat > 59) & (lon > -75) & (lon < -10) & (lat < 84))
    land = (e['z'] > 0) & ~ice
    oro = orogen_mask(g, 'data/tectonicplates-master/GeoJSON/PB2002_orogens.json')
    rows = json.loads(Path('outputs/erosion-law-check/217-20261023-202816/results.json').read_text())['rows']
    lo = np.radians([r['lon'] for r in rows]); la = np.radians([r['lat'] for r in rows])
    node = fields.nearest_nodes(g, np.stack((np.cos(la)*np.cos(lo), np.cos(la)*np.sin(lo), np.sin(la)), -1))
    rate = np.array([r['measured_m_myr'] for r in rows]); area = np.array([r['area_km2'] for r in rows])
    young = (land & oro)[node]; thick = young & (e['Tc'][node] >= 45e3); other = (land & ~oro)[node]
    out = {}
    for k, m in (('young', young), ('young_thick', thick), ('other', other)):
        out[k] = {'n': int(m.sum()), 'mean': float(np.sum(rate[m]*area[m])/np.sum(area[m])),
                  'median': float(np.median(rate[m]))}
    z = e['z'][node]
    out['bands'] = []
    for i in range(4):
        m = young & (z >= BAND_EDGES[i]) & (z < BAND_EDGES[i+1])
        out['bands'].append((int(m.sum()), float(np.sum(rate[m]*area[m])/np.sum(area[m])) if m.any() else np.nan))
    return out


def planet(arm, seed):
    r = json.loads((HERE/'runs'/f'replay_{arm}_{seed}.json').read_text())
    ed = np.array(r['edges']); mid = .5*(ed[1:]+ed[:-1])
    out = {'identical': r['identical'], 'epochs': r['epochs']}
    for k, c in r['classes'].items():
        h = np.array(c['hist']); cw = np.cumsum(h)/h.sum() if h.sum() else None
        out[k] = {'mean': c['vol_m3_per_myr']/c['area_m2_steps'] if c['area_m2_steps'] else np.nan,
                  'median': float(10**np.interp(.5, cw, mid)) if cw is not None else np.nan,
                  'area_mkm2': c['area_m2_steps']/r['steps']/1e12}
    out['bands'] = [(b[0]/r['steps']/1e12, b[1]/b[0] if b[0] else np.nan) for b in r['bands']]
    return out


def main():
    E = earth()
    print('Earth (OCTOPUS basins >= one 46 km cell, area-weighted mean / median of basins):')
    for k in ('young', 'young_thick', 'other'):
        print(f"  {k:12s} {E[k]['mean']:6.0f} / {E[k]['median']:5.0f} m/Myr ({E[k]['n']} basins)")
    print('  young orogen by height: ' + ', '.join(f'{b} {r:.0f} ({n})' for b, (n, r) in zip(BANDS, E['bands'])))
    P = {arm: {s: planet(arm, s) for s in SEEDS} for arm in ('False', 'True')}
    ratio = {}
    for arm, lab in (('False', 'control (plate)'), ('True', 'arm (local Airy)')):
        print(f'\n{lab}: identical {all(P[arm][s]["identical"] for s in SEEDS)} '
              f'({sum(P[arm][s]["epochs"] for s in SEEDS)} epochs)')
        for k in ('young', 'young_thick', 'other'):
            mean = np.array([P[arm][s][k]['mean'] for s in SEEDS]); med = np.array([P[arm][s][k]['median'] for s in SEEDS])
            ar = np.array([P[arm][s][k]['area_mkm2'] for s in SEEDS])
            lr = np.log10(mean/E[k]['mean'])
            print(f"  {k:12s} mean {mean.mean():6.0f} m/Myr (by seed " + ' '.join(f'{x:.0f}' for x in mean)
                  + f"), median {np.exp(np.log(med).mean()):5.0f}, area {ar.mean():5.1f} Mkm2; "
                  f"log10 ratio to Earth {lr.mean():+.2f} (sd {lr.std():.2f}) = x{10**lr.mean():.2f}")
            if k == 'young':
                ratio[arm] = lr.mean()
        bands = np.array([[P[arm][s]['bands'][i][1] for i in range(4)] for s in SEEDS])
        areas = np.array([[P[arm][s]['bands'][i][0] for i in range(4)] for s in SEEDS])
        print('  young orogen by height: ' + ', '.join(f'{b} {np.nanmean(bands[:, i]):.0f} ({areas[:, i].mean():.1f} Mkm2)'
                                                     for i, b in enumerate(BANDS)))
    side = {arm: 0 if abs(x) <= .2 else (1 if x > 0 else -1) for arm, x in ratio.items()}
    c, a = side['False'], side['True']
    if c == 0 and a == 0: call = 'B3: both as Earth\'s'
    elif c == 0 and a < 0: call = 'B1: the control as Earth\'s, the arm too slow'
    elif a == 0 and c > 0: call = 'B2: the arm as Earth\'s, the control too fast'
    elif c != 0 and c == a: call = 'B4: both miss Earth on the same side (' + ('fast' if c > 0 else 'slow') + ')'
    elif c != 0 and a != 0: call = 'B5: Earth between the two'
    else: call = f'other: control side {c}, arm side {a} (read with the nearest outcome)'
    print(f"\nyoung orogen log10 ratio: control {ratio['False']:+.2f}, arm {ratio['True']:+.2f} -> {call}")


if __name__ == '__main__':
    main()
