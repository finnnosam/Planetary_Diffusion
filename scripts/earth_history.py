"""Build an offline, synchronized PALEOMAP and development world atlas."""
import argparse
import base64
import json
from pathlib import Path

import numpy as np

from planet_grid.fields import equirect_nodes
from planet_grid.paths import DATA, OUTPUTS
from planet_grid.sphere_graph import CubeSphere
from scripts.earth_drift import AGES, REFERENCE, SEEDS, compare, snapshot
from scripts.simulate_plates import MAP_STOPS_M

# Elevation edges in metres. Zero belongs to water.
CUTS = [-4000, -2000, -200, 0, 200, 500, 1000, 2000, 4000]
# Sample the ordinary history ramp at fixed heights for readable discrete bands.
COLORS = [dict(MAP_STOPS_M)[z] for z in (-6000, -3000, -1500, -150, 0, 400, 800, 1300, 3000, 5200)]
LINK = 'https://www.earthbyte.org/webdav/ftp/Data_Collections/Scotese_Wright_2018_PaleoDEM/'


def read_earth(age):
    import h5py

    path, = DATA.glob(f'Scotese_Wright_2018*/*/*_{age}Ma.nc')
    with h5py.File(path) as f:
        lat, lon, z = (f[k][:] for k in ('lat', 'lon', 'z'))
    if not (np.allclose(lat, np.arange(-90, 91)) and np.allclose(lon, np.arange(-180, 181))
            and z.shape == (181, 361) and np.array_equal(z[:, 0], z[:, -1]) and np.isfinite(z).all()):
        raise ValueError(f'Unexpected PALEOMAP grid at {age} Ma')
    return (z[:-1, :-1]+z[1:, :-1]+z[:-1, 1:]+z[1:, 1:])[::-1]/4.


def model_maps(arm, seed, index):
    rows = []
    for age in AGES:
        with np.load(snapshot(arm, seed, age)) as d:
            if d['time_myr'] != -age:
                raise ValueError('Snapshot age mismatch')
            z = d['elevation_m'][index]
            if not np.isfinite(z).all():
                raise ValueError('Invalid simulation elevation')
            rows.append(reduce_grid(z, 4))
    return np.stack(rows)


def weights(n):
    return np.sin(np.pi*(np.arange(n)+.5)/n)[:, None]


def reduce_grid(z, k):
    """Area-weighted blocks on a regular cell-centred latitude/longitude grid."""
    h, w = z.shape[-2:]
    a = weights(h)
    return ((a*z).reshape(*z.shape[:-2], h//k, k, w//k, k).sum(axis=(-3, -1))
            / (a.reshape(h//k, k).sum(axis=1, keepdims=True)*k))


def turnover(a, b):
    """One minus the area-weighted Dice overlap of dry land in two maps."""
    w = weights(a.shape[0])
    return float(100*(w*(a ^ b)).sum()/((w*a).sum()+(w*b).sum()))


def statistics(maps):
    d = dict(zip(AGES, maps > 0, strict=True))
    out = {}
    for lag in (10, 40, 100, 250):
        changes = [turnover(d[t], d[t-lag]) for t in range(250, lag-1, -10)]
        out[str(lag)] = float(np.mean(changes))
        if lag == 10:
            out.update(early=float(np.mean(changes[:10])), recent=float(np.mean(changes[-4:])), stages=changes)
    out['last40'] = turnover(d[40], d[0])
    out['from_start'] = [turnover(d[250], d[t]) for t in AGES]
    return out


def code(z):
    return np.searchsorted(CUTS, z, side='left')


def projection(h):
    x, y = np.meshgrid((np.arange(2*h)+.5)/h-1, 1-(np.arange(h)+.5)*2/h)
    mask = x*x+y*y <= 1
    theta = np.arcsin(y[mask])
    lon = np.pi*x[mask]/np.cos(theta)
    lat = np.arcsin((2*theta+np.sin(2*theta))/np.pi)
    return mask, (90-np.degrees(lat)).astype(int), (180+np.degrees(lon)).astype(int) % 360


def poster(out, earth, sample, seed):
    import matplotlib
    matplotlib.use('Agg')
    import matplotlib.pyplot as plt
    from matplotlib.patches import Patch

    ink, paper = '#17344b', '#f7f5ee'
    mask, i, j = projection(460)
    palette = matplotlib.colors.to_rgba_array(COLORS)
    fig = plt.figure(figsize=(13, 16), facecolor=paper)
    fig.text(.044, .956, 'Continental drift over 250 million years', fontsize=22, color=ink, weight='bold')
    fig.text(.044, .925, 'Same projection and elevation scale at each date. Maps stay fixed in their respective frames.',
             fontsize=12, color=ink)
    for col, (name, maps) in enumerate([('Earth    /    PALEOMAP', earth), (f'Simulation    /    {seed}', sample)]):
        x = .109+.444*col
        fig.text(x+.209, .887, name, color=ink, weight='bold', fontsize=14, ha='center')
        for row, age in enumerate((250, 150, 100, 40, 0)):
            bottom = .72-.159*row
            ax = fig.add_axes([x, bottom, .418, .155])
            ax.axis('off')
            image = np.zeros((*mask.shape, 4))
            image[mask] = palette[code(maps[AGES.index(age)][i, j])]
            ax.imshow(image, interpolation='nearest')
            if col == 0:
                fig.text(.102, bottom+.077, f'{age} Ma' if age else 'Today', fontsize=12,
                         ha='right', va='center', color=ink, weight='bold')
    bands = ['≤ −4 km', '−4 to −2', '−2 to −0.2', 'Shelf', '0–200 m', '200–500', '0.5–1 km', '1–2', '2–4', '>4']
    fig.legend(handles=[Patch(color=c, label=k) for c, k in zip(COLORS, bands)], loc='center',
               bbox_to_anchor=(.51, .062), ncol=len(bands), handlelength=1, columnspacing=1, fontsize=10,
               frameon=False, labelcolor=ink)
    fig.text(.5, .028, 'Scotese & Wright (2018)  ·  CC BY 4.0  ·  Regridded to 1° cells  ·  '
             'Simulated example closest to the six-world mean relative motion', fontsize=10, color=ink, ha='center')
    fig.savefig(out/'comparison.png', dpi=130)
    plt.close(fig)


def encode(z):
    # One palette index per cell, preserving the land mask down to sub-metre elevations.
    return base64.b64encode(code(z).astype(np.uint8).tobytes()).decode('ascii')


def viewer(out, motion, stats, grids, labels, seed, groups):
    for name, stages in motion.items():
        if [r['age'] for r in stages] != list(range(250, 0, -10)) or len(grids[name]) != len(AGES):
            raise ValueError(f'Incomplete trajectory {name}')
    data = dict(ages=AGES, motion=motion, stats=stats, grids=grids, seed=seed, palette=COLORS, cuts=CUTS,
                labels=labels, groups=groups)
    template = Path(__file__).with_suffix('.html').read_text(encoding='utf-8')
    text = template.replace('@@SOURCE@@', LINK).replace('@@ATLAS@@', json.dumps(data, allow_nan=False))
    (out/'index.html').write_text(text, encoding='utf-8')
    print('Atlas', out/'index.html')


def build(arm, out):
    out.mkdir(parents=True, exist_ok=True)
    motion = compare(arm, out)
    means = np.array([np.mean([s['separation_km'] for s in motion[str(k)]]) for k in SEEDS])
    seed = list(SEEDS)[int(np.argmin(abs(means-means.mean())))]
    earth = np.stack([read_earth(t) for t in AGES])
    index = equirect_nodes(CubeSphere(217), 720)
    stats, grids = {}, {}
    for name in motion:
        z = earth if name == 'Earth' else model_maps(arm, int(name), index)
        stats[name] = {str(k): statistics(z if k == 1 else reduce_grid(z, k)) for k in (1, 3)}
        grids[name] = [encode(frame) for frame in z]
        if name == str(seed):
            poster(out, earth, z, seed)
    (out/'turnover.json').write_text(json.dumps(stats, indent=2, allow_nan=False))
    labels = {'Earth': 'Earth · PALEOMAP', **{str(s): f'World {s}' for s in SEEDS}}
    viewer(out, motion, stats, grids, labels, str(seed), {'Six worlds': list(map(str, SEEDS))})


if __name__ == '__main__':
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--arm', type=Path, default=REFERENCE)
    parser.add_argument('--out', type=Path, default=OUTPUTS/'earth-history')
    args = parser.parse_args()
    build(args.arm, args.out)
