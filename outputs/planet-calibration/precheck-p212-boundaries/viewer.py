"""Embed native line segments, classification flags and checkpoint evidence in an offline page."""
from base64 import b64encode
import csv
import json
from pathlib import Path

import numpy as np

from planet_grid.sphere_graph import CubeSphere
from reference import OUT, MODES, AGES
from measure import Edges, near, write


def encode(b):
    return b64encode(b).decode('ascii')


def main():
    g = CubeSphere(217)
    e = Edges(g)
    frames = []
    checks = []
    # Independent reference for the fast nearest-point implementation.
    rng = np.random.default_rng(212)
    u, v = e.mid[rng.integers(len(e.mid), size=(2, 180))]
    chord = np.linalg.norm(u[:, None]-v[None], axis=2).min(1)
    np.testing.assert_allclose(near(g, u, v), 2*g.radius/1e3*np.arcsin(chord/2))
    for t in sorted([*AGES, 199, 198, 39, 38], reverse=True):
        with np.load(OUT/f'edges/{t:03}.npz') as f:
            a = dict(f)
        ref = a['ref']
        modes = MODES if t in AGES else ('physical',)
        ix = np.unique(np.concatenate([ref]+[a[m] for m in modes]))
        # Four coordinates in hundredths of a degree, followed by type flags.
        data = np.zeros((len(ix), 5), dtype='<i2')
        data[:, :4] = np.rint(e.lines[ix]*100)
        data[np.searchsorted(ix, ref), 4] = np.where(a['direct'], 1, 2)
        points = g.xyz[a['fill']]
        for m in modes:
            model = a[m]
            diff = a[m+'_sim']
            flags = np.where(diff > 250, 3, np.where(diff > 100, 2, 1))
            data[np.searchsorted(ix, model), 4] |= flags << (2+2*MODES.index(m))
            far = model[diff > 250]
            # Conservative sensitivity check. Discard everything near a non-rigid or missing grid point.
            interior = near(g, e.mid[far], points) > 250 if len(points) else np.ones(len(far), bool)
            checks.append(dict(age=t, mode=m, km=e.km[model].sum(), beyond250=e.km[far].sum(),
                               beyond250_excluding_gaps=e.km[far[interior]].sum()))
        frames.append(dict(age=t, extra=t not in AGES, edges=encode(data.tobytes())))
    write('sensitivity.csv', checks)
    stats = {}
    for filename in ('boundaries', 'replays'):
        with (OUT/f'{filename}.csv').open() as f:
            for r in csv.DictReader(f):
                stats.setdefault(r['mode']+r['age'], {k: float(r[k]) for k in (
                    'sim_km', 'ref_km', 'ref_within100', 'sim_within100', 'sim_within250', 'sim_p95')})
    html = Path(__file__).with_name('viewer.html').read_text(encoding='utf8')
    page = html.replace('@@DATA@@', json.dumps(dict(stats=stats, frames=frames), separators=(',', ':')))
    page = page.replace('@@TEST@@', encode((OUT/'transfer.png').read_bytes()))
    (OUT/'index.html').write_text(page, encoding='utf8')
    print(len(page), 'characters', len(frames), 'dates')


if __name__ == '__main__':
    main()
