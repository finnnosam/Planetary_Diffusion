"""Locate the 1 Ma Earth warning on both the world grid and the rotating material grid."""
from contextlib import ExitStack
import json
from pathlib import Path
import sys
from unittest.mock import patch

import numpy as np

from planet_tectonics import crust, sim as solver
from scripts.earth_drift import snapshot
from scripts.plate_origins import monitor, erosion_peak, FIELDS
from late import resume

CELL = 60558
SITE = 87052


def material(sim):
    for pl in sim.plates:
        if pl.id == 13 and pl.mask[SITE]:
            k = int(sim._forward_nodes(pl)[SITE])
            return (k, 'under', int(pl.under[SITE]), 'crust,sed,rock', float(pl.thick[SITE]),
                    float(pl.sed[SITE]), float(pl.rock[SITE]))
    return None


def sensitivity(sim, before):
    j = CELL
    z = sim.state()['elevation_m']
    assert z.argmax() == j
    w = sim.world
    print('solid column', w['thick'][j], w['sed'][j], w['rock'][j], 'bulk', sim._surface[2][j])
    original = sim.sea_level
    with patch.object(sim, 'sea_level', sim.loading_sea_level):
        for remove in [False, True]:
            for undo in [False, True]:
                s = w['sed'].copy()
                th = w['thick'].copy()
                if remove:
                    s[j] = 0.
                if undo:
                    th[j] = before
                h, _, sea = sim.surface(th, s)
                print('remove local sed', remove, 'undo net crust gain', undo, 'height, max, sea',
                      h[j], h.max(), sea)
                if not remove and not undo:
                    np.testing.assert_allclose(z, h, rtol=0, atol=.005)
    assert sim.sea_level == original


def probe(root, folder, departure):
    sim = resume(root, folder, departure)
    expected = json.loads((root/'historical/seed0/history.json').read_text())['series']
    for t in range(departure, 0, -1):
        before = material(sim)
        rift, spread, subduct = sim._rift, sim._funded_flow, sim._subduction_thickening
        volcanic, foundering = sim.mantle.volcanic, solver.eclogite_loss
        shorten, erode = crust.margin_shortening, sim._erode
        updates = {}

        def pull():
            result = rift()
            updates['rift'] = result[CELL]
            return result

        def flow(a, r, dt):
            v, rem = spread(a, r, dt)
            updates.update(start=float(a[CELL]), flow=float((v+rem-r-a)[CELL]))
            return v, rem

        def measured(fn, key):
            def call(*a, **kw):
                result = fn(*a, **kw)
                updates[key] = float(result[CELL])
                return result
            return call

        def surface(th):
            entries = []
            for slot, (ws, cs, wt) in sim._tent.items():
                pl = sim.plates[slot]
                if pl.id == 13:
                    for n in np.flatnonzero(((cs == SITE) & (wt > 0.)).any(axis=1)):
                        entries.append((int(ws[n]), float(wt[n, cs[n] == SITE].sum())))
            a, b = erode(th)
            total = sum(updates.get(k, 0.) for k in ('rift','start','flow','subduct','volcanic','foundering'))
            np.testing.assert_allclose(total, th[CELL], atol=1.e-6, rtol=0.)
            if t == 2:
                print('crystalline m', {k: float(v) for k, v in updates.items()}, 'final before cut', th[CELL])
                print('sediment at assembly', sim.world['sed'][CELL], 'rock', sim.world['rock'][CELL])
            print('read at', 1-t, [(i, round(f, 4), round(float(b[i]), 3)) for i, f in entries], flush=True)
            return a, b

        with ExitStack() as stack:
            for parent, key, fun in [(sim, '_rift', pull), (sim, '_funded_flow', flow),
                    (sim, '_subduction_thickening', measured(subduct, 'subduct')),
                    (crust, 'margin_shortening', measured(shorten, 'shortening')),
                    (sim.mantle, 'volcanic', measured(volcanic, 'volcanic')),
                    (solver, 'eclogite_loss', measured(foundering, 'foundering')), (sim, '_erode', surface)]:
                stack.enter_context(patch.object(parent, key, fun))
            sim.step()
        st = sim.state()
        row = dict(**monitor(sim, st), **erosion_peak(sim, st))
        assert row == expected[251-t]
        if sim.t % 5 == 0:
            with np.load(snapshot(root/'historical', 0, int(-sim.t))) as a:
                for k in FIELDS:
                    np.testing.assert_array_equal(st[k], a[k])
        print('arrival', int(sim.t), 'before', before, 'after', material(sim), flush=True)
        if t == 2:
            sensitivity(sim, updates['start'])


if __name__ == '__main__':
    for age in (2, 10):
        probe(Path(sys.argv[1]), sys.argv[2], age)
