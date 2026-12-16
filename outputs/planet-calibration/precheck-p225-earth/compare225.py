"""Read pass 219 Earth trajectories and pass 224 prescribed trajectories by modern site ID."""
import json
from pathlib import Path

import numpy as np

from planet_grid.paths import OUTPUTS
from planet_reviews.geography import wmedian
from scripts.earth_event_atlas import save

OUT = OUTPUTS / 'earth-observed-225'
SRC = OUTPUTS / 'earth-sources-219'
SIM = OUTPUTS / 'earth-lowering-224'
NAMES = ['Australia', 'Amazon', 'Parana', 'Europe']
AGES = np.arange(0, 46, 5)
WINDOWS = [[(8, 3), (31, 0), (6, 5)], [(25, 20), (42, 9), (22, 21)],
           [(24, 19), (38, 11), (22, 21)]]
SITES = [15144, 12703, 15369]


def curves():
    t, h = np.loadtxt(OUT / 'miller2020rsl-sm-noaa.txt', skiprows=100).T
    u, v = np.loadtxt(OUTPUTS / 'earth-tracks-216/Haq2024_Hybrid_SealevelCurve_Longterm.dat').T
    return {'Miller': (t / 1000, h), 'Haq': (u, v)}


def delta(curve, old, young):
    t, z = curve
    assert np.all(np.diff(t) > 0)
    if young < t.min() or old > t.max():
        return None
    return np.interp(young, t, z) - np.interp(old, t, z)


def sample_dates(old, young):
    """The younger map owns the shared endpoint."""
    return AGES[(AGES <= old) & (AGES > young)]


def classes(f, strict):
    land, sea = (f & 3) != 0, (f & 4) != 0
    support = (land | sea) & ((f & 8) == 0)
    if strict:
        support &= land != sea
    return support, sea & ~land


def run():
    sea = curves()
    a = dict(np.load(SIM / 'points.npz'))
    idx = a['site'] - 1
    assert np.unique(idx).size == len(idx)
    w, reg = a['area'], a['region']
    lon, lat = a['cells'] % 360 - 179.5, 89.5 - a['cells'] // 360
    with np.load(SRC / 'paired.npz') as p:
        np.testing.assert_array_equal(p['cells'][idx], a['cells'])
        earth = p['z'][:, 0, :len(AGES), :][:, :, idx]
    c = dict(np.load(SRC / 'classes.npz'))
    np.testing.assert_array_equal(c['cells'][idx], a['cells'])
    sim = np.empty_like(earth)
    levels, native, mapped = [], [], []
    for t in range(46):
        with np.load(SIM / f'sample/{t:03}.npz') as d:
            mapped.append(d['marine'])
            if t % 5 == 0:
                sim[:, t // 5] = [d['raw'], d['marine']]
            levels.append(d['sea'][0])
            native.append(d['ground'])
    z = np.array([earth, sim])
    assert np.isfinite(z).all()
    assert np.all((z[:, 1] <= 0) <= (z[:, 0] <= 0))
    maps, pairs, intervals, events, sites = [], [], [], [], []
    masks = {name: reg == i for i, name in enumerate(NAMES)}
    masks.update(AusNorth=(reg == 0) & (lat > -25), AusSouth=(reg == 0) & (lat < -25),
                 AmazonWest=(reg == 1) & (lon < -65), AmazonEast=(reg == 1) & (lon > -65),
                 Chaco=(reg == 2) & (lat > -32) & (lat < -26) & (lon < -60) & (lon > -63),
                 Mesopotamia=(reg == 2) & (lat > -31) & (lat < -28) & (lon > -59) & (lon < -57))
    for name, k in masks.items():
        weights = w[k]

        def avg(v):
            return np.average(v, weights=weights)

        def pct(b):
            return 100 * avg(b)

        for m, mode in enumerate(['raw', 'marine']):
            for j, t in enumerate(AGES):
                e, s = z[:, m, j][:, k]
                maps.append(dict(region=name, mode=mode, ma=t, sites=k.sum(), Mkm2=weights.sum(),
                                 earth=pct(e <= 0), sim=pct(s <= 0), extra=pct((e > 0) & (s <= 0)),
                                 missed=pct((e <= 0) & (s > 0)), earth_m=avg(e), sim_m=avg(s),
                                 earth_below_200=pct(e <= -200), sim_below_200=pct(s <= -200),
                                 earth_median=wmedian(e, weights), sim_median=wmedian(s, weights)))
                if j:
                    for v, source in enumerate(['Earth', 'sim']):
                        old, new = z[v, m, j][k], z[v, m, j-1][k]
                        diff = new - old
                        native_delta = avg((native[t-5]-native[t])[k]) if v else None
                        pairs.append(dict(region=name, mode=mode, source=source, older=t, younger=t-5,
                                          mean_m=avg(diff), median_m=wmedian(diff, weights),
                                          sim_native_ground_m=native_delta,
                                          sim_native_relative_m=(native_delta-levels[t-5]+levels[t]) if v else None,
                                          falling=pct(diff < 0), newly_wet=pct((old > 0) & (new <= 0)),
                                          emerged=pct((old <= 0) & (new > 0))))
            for i, span in enumerate(c['spans'][:4]):
                f = c['flags'][i, idx]
                for strict in [False, True]:
                    ok, wet = classes(f, strict)
                    use = ok & (c['plates'][i, idx] > 0) & k
                    if not use.any():
                        continue
                    for scale, (old, young) in zip(['original', 'ICS'], span.reshape(2, 2)):
                        dates = sample_dates(old, young)
                        e, s = (z[:, m][:, dates // 5] <= 0).any(axis=1)
                        def share(b):
                            return 100 * w[use & b].sum() / w[use].sum()
                        intervals.append(dict(region=name, mode=mode, scale=scale, strict=int(strict),
                                              older=old, younger=young, ages=' '.join(map(str, dates)),
                                              coverage=pct(use[k]), cao=share(wet), atlas=share(e),
                                              sim=share(s), sim_only=share(s & ~e & ~wet)))
    for i, windows in enumerate(WINDOWS):
        k = reg == i
        for old, young in windows:
            events.append(dict(region=NAMES[i], older=old, younger=young,
                               sim_ground=np.average((native[young]-native[old])[k], weights=w[k]),
                               sim_sea=levels[young]-levels[old],
                               **{f'{key}_le_{abs(cut)}m_pct': 100*np.average(mapped[t][k] <= cut, weights=w[k])
                                  for key, t in [('start', old), ('end', young)] for cut in [0, -200]},
                               **{n: delta(v, old, young) for n, v in sea.items()}))
        q = np.flatnonzero(a['site'] == SITES[i]).item()
        for j, t in enumerate(AGES):
            sites.append(dict(region=NAMES[i], site=SITES[i], lon=lon[q], lat=lat[q], ma=t,
                              earth_raw=earth[0,j,q], earth_marine=earth[1,j,q],
                              sim_raw=sim[0,j,q], sim_marine=sim[1,j,q]))
    for label, rows in [('maps', maps), ('pairs', pairs), ('intervals', intervals),
                        ('events', events), ('sites', sites)]:
        save(OUT / f'{label}.csv', rows)
    viewer = Path(__file__).with_name('viewer.html')
    if viewer.exists():
        from scripts.earth_history import read_earth
        y, x = np.nonzero(read_earth(0) > 0)
        land = np.column_stack((x - 179.5, 89.5 - y)).tolist()
        data = dict(land=land, ages=AGES.tolist(), names=NAMES, points=np.array([lon, lat, reg, w, a['site']]).T.tolist(),
                    z=z.tolist(), events=events, levels=levels)
        (OUT / 'index.html').write_text(viewer.read_text(encoding='utf8').replace(
            '__DATA__', json.dumps(data, allow_nan=False, separators=(',', ':'))), encoding='utf8')


if __name__ == '__main__':
    run()
