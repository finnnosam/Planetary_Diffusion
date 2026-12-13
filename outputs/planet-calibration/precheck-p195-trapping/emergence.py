"""Symmetric split of native land differences on two historical trajectories, at solved sea level."""
from pathlib import Path
import sys

import numpy as np

from planet_grid.sphere_graph import CubeSphere
from planet_reviews.geography import marine_surface
from scripts.earth_drift import AGES, snapshot


def loaded(path):
    with np.load(path) as snap:
        return snap['continental'].astype(bool), snap['elevation_m'].astype(float)


def split(a, cont, land):
    def area(mask):
        return a[mask].sum()
    f, g = [area(x) for x in cont]
    l, m = [area(x & y) for x, y in zip(cont, land)]
    u, v = l/f, m/g
    shore = [area(~x & y) for x, y in zip(cont, land)]
    delta = area(land[1])-area(land[0])
    size = (g-f)*(u+v)/2.
    fraction = (v-u)*(f+g)/2.
    islands = shore[1]-shore[0]
    np.testing.assert_allclose(delta, size+fraction+islands, atol=1.e-10)
    same = cont[0] & cont[1]
    common = area(same & land[1])-area(same & land[0])
    return [delta, size, fraction, islands, common, area(cont[0] != cont[1]), f, g, 100*u, 100*v]


def report(old, new):
    graph = CubeSphere(217)
    area = graph.area/1.e12
    for arm in ['free', 'prescribed']:
        rows = {'raw': [], 'marine': []}
        for age in AGES:
            if arm == 'free':
                paths = [snapshot(root/'historical', 0, age) for root in (old, new)]
            else:
                paths = [old/'complete'/f'{age:03d}.npz', new/'forced'/f'{age:03d}.npz']
            cont, z = zip(*(loaded(p) for p in paths))
            for reading, heights in [('raw', z), ('marine', [marine_surface(a, graph)[0] for a in z])]:
                rows[reading].append(split(area, cont, [a > 0 for a in heights]))
        print('million km²: net, size, emerged, ocean land, common, changed mask, continent A B, emerged % A B')
        for key, r in rows.items():
            a = np.array(r)
            late = a[np.array(AGES) <= 40]
            assert len(late) == 9
            print(arm, key, 'mean', late.mean(0).round(3), 'dates lost with falling emerged',
                  ((late[:, 0] < 0) & (late[:, 2] < 0)).sum())
            print('present', a[-1].round(3))
            print('first difference > 1 million km²',
                  [t for t, x in zip(AGES, a[:, 5]) if x > 1.][:1])


def generated(arms):
    if len(arms) != 2:
        raise ValueError('Provide two development arms')
    graph = CubeSphere(217)
    area = graph.area/1.e12
    for key in ('raw', 'marine'):
        series = []
        for seed in range(1001, 1007):
            rows = []
            for age in range(40, -1, -5):
                cont, z = zip(*(loaded(snapshot(p, seed, age)) for p in arms))
                heights = z if key == 'raw' else [marine_surface(v, graph)[0] for v in z]
                rows.append(split(area, cont, [a > 0 for a in heights]))
            series.append(rows)
        x = np.array(series)
        print(key, 'net, size, emerged, ocean land, common, changed mask, continent A B, emerged % A B')
        for label, window in [('late', x.mean(1)), ('present', x[:, -1])]:
            print(label, window.mean(0).round(3), 'paired sd', window.std(0, ddof=1).round(3))
            print('per-seed net', window[:, 0].round(3), 'emerged', window[:, 2].round(3))


if __name__ == '__main__':
    if sys.argv[1] == '--generated':
        generated(list(map(Path, sys.argv[2:])))
    else:
        report(*map(Path, sys.argv[1:]))
