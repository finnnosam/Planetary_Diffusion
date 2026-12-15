"""Compare both directions on the native mesh. No assignment between model and reconstruction IDs."""
import csv
from itertools import combinations

import numpy as np

from planet_grid.jit import njit
from planet_grid.sphere_graph import CubeSphere
from planet_tectonics.graphops import fill_label_gaps
from scripts.earth_drift import AGES
from scripts.earth_forced import load_stage
from reference import MODES, OUT, RUN


def unit(x):
    return x/np.linalg.norm(x, axis=1)[:, None]


def distance(d, radius):
    return 2*np.arcsin(np.clip(d/2, 0., 1.))*radius/1000


def coords(x):
    return np.degrees(np.column_stack((np.arctan2(x[:, 1], x[:, 0]), np.arcsin(x[:, 2]))))


class Edges:
    def __init__(self, g):
        # Two quads share each side, including across cube seams. Join their centres.
        a = g.node_of_entry.reshape(6, g.n+1, g.n+1)
        q = np.stack((a[:, :-1, :-1], a[:, :-1, 1:], a[:, 1:, 1:], a[:, 1:, :-1]), -1).reshape(-1, 4)
        centers = unit(g.xyz[q].sum(1))
        end = np.roll(q, -1, axis=1)
        key = (np.minimum(q, end)*g.size+np.maximum(q, end)).ravel()
        ids = key.argsort().reshape(-1, 2)
        np.testing.assert_array_equal(key[ids[:, 0]], key[ids[:, 1]])
        self.i, self.j = np.divmod(key[ids[:, 0]], g.size)
        assert len(self.i) == g.axis.sum()//2 == len(np.unique(key))
        a, b = centers[ids[:, 0]//4], centers[ids[:, 1]//4]
        self.mid = unit(a+b)
        self.km = distance(np.linalg.norm(a-b, axis=1), g.radius)
        self.lines = np.column_stack((coords(a), coords(b)))

    def trace(self, labels):
        return np.flatnonzero(labels[self.i] != labels[self.j])


@njit(cache=True)
def closest(x, sorted_y):
    # Expand about the closest x coordinate. Stop once dx alone exceeds the best chord.
    out = np.empty(len(x))
    for i in range(len(x)):
        a, b, c = x[i]
        pos = np.searchsorted(sorted_y[:, 0], a)
        best = 5.
        for direction in (-1, 1):
            j = pos if direction == 1 else pos-1
            while 0 <= j < len(sorted_y):
                dx = (sorted_y[j, 0]-a)**2
                if dx >= best:
                    break
                best = min(best, dx+(sorted_y[j, 1]-b)**2+(sorted_y[j, 2]-c)**2)
                j += direction
        out[i] = np.sqrt(best)
    return out


def near(g, x, y):
    assert len(y)
    return distance(closest(x, y[np.argsort(y[:, 0])]), g.radius)


@njit(cache=True)
def tiny(labels, nbr):
    # Count pieces even with diagonal connectivity, so a thin diagonal plate stays intact.
    seen = np.zeros(len(labels), np.bool_)
    small = np.zeros(len(labels), np.bool_)
    work = np.empty(len(labels), np.int64)
    pieces = 0
    for i in range(len(labels)):
        if seen[i]:
            continue
        work[0], seen[i] = i, True
        n, k = 1, 0
        while k < n:
            for j in nbr[work[k]]:
                if j >= 0 and not seen[j] and labels[i] == labels[j]:
                    seen[j] = True
                    work[n] = j
                    n += 1
            k += 1
        if n <= 4:
            pieces += 1
            small[work[:n]] = True
    return small, pieces


def scores(w, d, pre):
    order = np.argsort(d)
    total = w.sum()
    assert total > 0 and np.isfinite(d).all()
    vals = d[order[np.searchsorted(np.cumsum(w[order]), total*np.array([.5, .95]))]]
    result = dict(km=total, median=vals[0], p95=vals[1])
    for t in (0, 50, 100, 250):
        result[f'within{t}'] = 100*w[d <= t].sum()/total
    return {pre+'_'+k: float(v) for k, v in result.items()}


def reference(g, age):
    with np.load(OUT/f'reference/{age:03}.npz') as a:
        lines = a['lines']
        if age in (250, 0):
            raw = a['owner']
        else:
            with np.load(RUN/f'measured/stages/{age:03}.npz') as src:
                raw = src['owner']
    labels, _ = fill_label_gaps(raw.astype(np.int64), g.nbr, g.dist)
    assert labels.min() >= 0
    return labels, raw < 0, lines


def write(name, rows):
    with (OUT/name).open('w', newline='') as f:
        w = csv.DictWriter(f, fieldnames=rows[0])
        w.writeheader()
        w.writerows(rows)


def run():
    g = CubeSphere(217)
    e = Edges(g)
    records, pairs, extremes = [], [], []
    (OUT/'edges').mkdir(exist_ok=True)
    for age in AGES:
        labels, fill, lines = reference(g, age)
        ref = e.trace(labels)
        direct = ~(fill[e.i[ref]] | fill[e.j[ref]])
        expected = e.mid[ref]
        prev = None
        if age < 240:
            previous = load_stage(RUN/'measured/stages', age+1, g)[0]
            prev = e.trace(previous)
        v = lines[:, :3]
        base = near(g, v, expected)
        a = dict(ref=ref, direct=direct, fill=fill)
        for m in MODES:
            with np.load(RUN/m/f'forced/{age:03}.npz') as data:
                assert data['time_myr'] == -age
                owner = data['plate_id']
            ix = e.trace(owner)
            sim = e.mid[ix]
            if age == 250:
                with np.load(RUN/m/'initial.npz') as data:
                    np.testing.assert_array_equal(owner, data['owner'])
            fwd = near(g, expected, sim)
            rev = near(g, sim, expected)
            src = near(g, v, sim)
            small, pieces = tiny(owner, g.nbr)
            mark = small[e.i[ix]] | small[e.j[ix]]
            w = e.km[ix]
            row = dict(age=age, mode=m, fill_pct=100*g.area[fill].sum()/g.area.sum(),
                       pieces=pieces, tiny_pct=100*w[mark].sum()/w.sum(),
                       far_tiny_km=w[mark & (rev > 250)].sum(),
                       **scores(e.km[ref], fwd, 'ref'), **scores(w, rev, 'sim'),
                       **scores(e.km[ref[direct]], fwd[direct], 'rigid'),
                       **scores(lines[:, 3], base, 'source_grid'), **scores(lines[:, 3], src, 'source'))
            for tag, kind in ((1, 'trench'), (2, 'ridge')):
                sel = lines[:, 4] == tag
                row.update(scores(lines[sel, 3], src[sel], kind))
            row['departure_recall'] = row['departure_precision'] = None
            if prev is not None:
                row['departure_recall'] = scores(e.km[prev], near(g, e.mid[prev], sim), 'p')['p_within100']
                row['departure_precision'] = scores(w, near(g, sim, e.mid[prev]), 'p')['p_within100']
            records.append(row)
            for name, pos, d in (('rigid', expected[direct], fwd[direct]), ('sim', sim, rev)):
                j = d.argmax()
                lon, lat = coords(pos[j:j+1])[0]
                extremes.append(dict(age=age, mode=m, side=name, lon=lon, lat=lat, km=d[j]))
            a.update({m: ix, m+'_ref': fwd.astype(np.float32), m+'_sim': rev.astype(np.float32), m+'_tiny': mark})
        for u, z in combinations(MODES, 2):
            for x, y in ((u, z), (z, u)):
                pairs.append(dict(age=age, start=x, other=y,
                                  **scores(e.km[a[x]], near(g, e.mid[a[x]], e.mid[a[y]]), 'match')))
        np.savez_compressed(OUT/f'edges/{age:03}.npz', **a)
        print(age, *(round(row[k], 1) for k in ('ref_within100','sim_within100','source_within100','tiny_pct')), flush=True)
    write('boundaries.csv', records)
    write('pairs.csv', pairs)
    write('extremes.csv', extremes)


if __name__ == '__main__':
    run()
