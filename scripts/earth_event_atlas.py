"""Modern reference footprints for the prescribed event diagnosis."""
import csv

import numpy as np

from planet_grid.fields import equirect_nodes
from planet_grid.paths import OUTPUTS
from planet_grid.sphere_graph import CubeSphere
from planet_reviews.atlas_terrain import grid, reduce_grid
from planet_reviews.geography import marine_surface
from planet_tectonics.graphops import components
from scripts.earth_drift import snapshot
from scripts.earth_history import read_earth
from scripts.earth_event_replay import ROOT, OUT

BOXES = dict(Australia=(112, 154, -39, -11), Amazon=(-76, -48, -15, 5),
             Parana=(-67, -48, -39, -15), Europe=(5, 48, 46, 57))


def coords(xyz):
    return np.degrees(np.arctan2(xyz[:, 1], xyz[:, 0])), np.degrees(np.arcsin(xyz[:, 2]))


def boxes(x, y):
    return {name: (x >= x0) & (x < x1) & (y >= y0) & (y < y1)
            for name, (x0, x1, y0, y1) in BOXES.items()}


def low(z):
    return (z > 0) & (z <= 200)


def main_water(z, g):
    wet = z <= 0
    if not wet.any():
        return wet
    labels = components(wet, g.nbr)
    return labels == np.bincount(labels[wet], weights=g.area[wet]).argmax()


def largest(g, a, sel):
    lab = components(sel, g.nbr)
    return np.bincount(lab[sel], weights=a[sel]).max(initial=0.)


def save(path, rows):
    with path.open('w', newline='') as f:
        w = csv.DictWriter(f, fieldnames=list(rows[0]))
        w.writeheader()
        w.writerows(rows)


def references(g):
    x, y = coords(g.xyz)
    return read_earth(0)[(90-y).astype(int).clip(0, 179), (180+x).astype(int) % 360]


def endpoint(g, arms, folder):
    idx = equirect_nodes(g, 720)
    y, x = np.indices((180, 360)).reshape(2, -1)
    results = []
    with np.load(OUTPUTS/'planet-reference/earth-n217.npz') as data:
        etopo = data['elevation_m']
    for scale, graph, a, ref, masks in [
        ('atlas', grid(180), grid(180).area/1e6, read_earth(0).ravel(), boxes(x-179.5, 89.5-y)),
        ('native', g, g.area/1e12, references(g), boxes(*coords(g.xyz))),
        ('ETOPO', g, g.area/1e12, etopo, boxes(*coords(g.xyz))),
    ]:
        for arm, path in arms.items():
            with np.load(path) as d:
                z, c = d['elevation_m'], d['continental']
            if scale == 'atlas':
                z, c = (reduce_grid(v[idx], 4).ravel() for v in (z, c))
            for mode in ['raw', 'marine']:
                u, v = (ref, z) if mode == 'raw' else (marine_surface(h, graph)[0] for h in (ref, z))
                for name, m in masks.items():
                    q = m & low(u)
                    high = m & (u > 200)
                    results.append(dict(scale=scale, arm=arm, mode=mode, region=name, low=a[q].sum(),
                                        flooded=a[q & (v <= 0)].sum(), missing=a[q & (c < .5)].sum(),
                                        retained=a[q & low(v)].sum(), connected=largest(graph, a, q & low(v)),
                                        ref_connected=largest(graph, a, q), box_connected=largest(graph, a, m & low(v)),
                                        high=a[high].sum(), high_wet=a[high & (v <= 0)].sum(),
                                        other_water=a[m & ~q & (v <= 0)].sum(),
                                        bias=np.average(v[q]-u[q], weights=a[q])))
    save(folder/'endpoint.csv', results)


if __name__ == '__main__':
    endpoint(CubeSphere(217), dict(forced=ROOT/'forced/000.npz', free=snapshot(ROOT/'historical', 0, 0)), OUT)
