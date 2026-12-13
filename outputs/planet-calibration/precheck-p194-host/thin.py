"""Follow the earliest thin columns through the exact 130–85 Ma prescribed replay."""
from contextlib import ExitStack
from pathlib import Path
import sys
from unittest.mock import patch

import numpy as np

from planet_tectonics import composition
from scripts import earth_forced as d

PLATE, CELL = 4, 190683


def at(sim):
    p = next((p for p in sim.plates if p.id == PLATE), None)
    if p is None or not p.mask[CELL]:
        return None
    return (float(p.thick[CELL]), int(p.under[CELL]), bool(p.cont[CELL]))


def trace(root, folder):
    drive, strain = d.drive, composition._strain_debit

    def follow(sim, hosts, stage, t):
        data = {}
        tent, step, erode, flow = sim._tent_return, sim.step, sim._erode, sim._funded_flow
        extend, strips = sim._backarc_extension, sim._backarc_strips
        data['prior'] = at(sim)

        def begin():
            data['transferred'] = at(sim)
            data['ids'] = [p.id for p in sim.plates]
            step()

        def segment(near, distance, thick, remaining):
            result = extend(near, distance, thick, remaining)
            for i, front, v in sim.backarc_steps:
                slot = sim.owner_slot[i]
                j = sim._claim_idx[slot, front]
                h = v/sim.g.area[j]
                if h < 100.:
                    js = np.flatnonzero((near == i) & (result < 0))
                    np.testing.assert_allclose(-result[js]@sim.g.area[js], v, rtol=1.e-10)
                    print('strip', t-1, 'new', sim.plates[slot].id, int(j), h, 'front', front,
                          'sources', [(int(u), thick[u], remaining[u], result[u]) for u in js])
            return result

        def placed():
            print('before backarc', t-1, at(sim), 'all thin',
                  [(p.id, int(u), float(p.thick[u])) for p in sim.plates
                   for u in np.flatnonzero(p.mask & (p.thick < 1.))])
            strips()
            print('after backarc', t-1, at(sim), 'all thin',
                  [(p.id, int(u), float(p.thick[u])) for p in sim.plates
                   for u in np.flatnonzero(p.mask & (p.thick < 1.))])

        def solve(before, rift, dt):
            th, unpaid = flow(before, rift, dt)
            data['start'] = before
            data['rift'] = rift
            data['flow'] = th-before+unpaid-rift
            return th, unpaid

        def cut(th):
            result = erode(th)
            data['pre'] = th.copy()
            data['cut'] = result[0]
            return result

        def rescale(avail, loss, area, target):
            debit = strain(avail, loss, area, target)
            if debit is not None:
                ids = np.flatnonzero((avail-debit < 1.) & (avail >= 1.))
                for i in ids:
                    print('strain correction', t, 'start', avail[i], 'tentative', loss[i],
                          'final', debit[i], 'target', target, 'donors', int((loss > 0).sum()))
            return debit

        def material(k, pl, wn, change, name, geometry):
            js, inc = tent(k, pl, wn, change, name, geometry)
            if name != 'thick':
                return js, inc
            start = pl.thick[js].astype(float)
            watch = (start+inc < 1.) & (start >= 1.)
            if pl.id == PLATE:
                watch |= js == CELL
            if watch.any():
                ws, cs, _ = sim._tent[k]
                fl = geometry[0]
                for i in np.flatnonzero(watch):
                    j = js[i]
                    w = ws[((cs == j) & (fl > 0)).any(1)]
                    if not len(w):
                        w = [wn[j]]
                    details = [(int(u), *[round(float(data[key][u]), 5)
                                         for key in ['start', 'rift', 'flow', 'pre', 'cut']],
                                round(float(change[u]), 5)) for u in w]
                    print('return', t-1, pl.id, j, 'thickness', start[i], 'increment', inc[i],
                          'remainder', start[i]+inc[i], 'world inputs', details)
            return js, inc

        with ExitStack() as stack:
            stack.enter_context(patch.object(composition, '_strain_debit', rescale))
            for key, value in dict(step=begin, _funded_flow=solve, _erode=cut, _tent_return=material,
                                   _backarc_extension=segment, _backarc_strips=placed).items():
                stack.enter_context(patch.object(sim, key, value))
            result = drive(sim, hosts, stage, t)
        if t == 89:
            out = root/'thin-trace'
            out.mkdir(exist_ok=True)
            if not (out/'restart-088.npz').exists():
                d.save_checkpoint(root, out, sim, result[0])
        st = sim.state()
        thin = np.flatnonzero(st['crust_thickness_m'] < 1.)
        for u in thin:
            print('thin world sources', int(u),
                  [(data['ids'][k], int(j), float(wt[n, cs[n] == j].sum()))
                   for k, (ws, cs, wt) in sim._tent.items() for n in np.flatnonzero(ws == u)
                   for j in np.unique(cs[n, wt[n] > 0])])
        print('arrival', t-1, 'prior', data['prior'], 'transferred', data['transferred'],
              'end', at(sim), 'thin world', thin.tolist(), flush=True)
        return result

    with patch.object(d, 'drive', follow):
        d.verify(root, folder, 130, 85)


if __name__ == '__main__':
    trace(Path(sys.argv[1]), sys.argv[2])
