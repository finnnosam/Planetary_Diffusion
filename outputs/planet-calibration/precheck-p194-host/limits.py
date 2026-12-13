"""Replay the column minima and instantaneous highs on verified Earth Motion intervals."""
from contextlib import ExitStack
from pathlib import Path
import sys
from unittest.mock import patch

import numpy as np
from scripts import earth_forced as d


def lowest(plates):
    values = []
    for p in plates:
        js = np.flatnonzero(p.mask)
        if len(js):
            j = js[p.thick[js].argmin()]
            values.append((float(p.thick[j]), p.id, int(j), int(p.under[j])))
    return min(values)


def audit(root, folder, age, stop):
    original = d.drive

    def traced(sim, hosts, stage, age):
        pl0 = lowest(sim.plates)
        events = []
        merge, step = sim.merge, sim.step
        rift, flow, erode = sim._rift, sim._funded_flow, sim._erode
        columns = {}

        def combine(big, small):
            merge(big, small)
            events.append((f'{small.id}->{big.id}', lowest(sim.plates), round(float(big.thick[big.mask].max()))))

        def assigned():
            events.append(('after transfers', lowest(sim.plates)))
            step()

        def stretched():
            columns['assembled'] = sim.world['thick'].copy()
            r = rift()
            columns['rift'] = r
            return r

        def flowed(before, rift, dt):
            y, left = flow(before, rift, dt)
            columns['flow'] = y-before+left-rift
            return y, left

        def surface(th):
            result = erode(th)
            columns['pre'] = th.copy()
            columns['cut'] = result[0]
            columns['sed'] = sim.world['sed'].copy()
            columns['new'] = sim.new_crust.copy()
            z = sim.z_last
            lo = int((th+result[0]).argmin())
            hi = int(z.argmax())
            print('arrival', age-1, 'prior material min', pl0, 'events', events)
            for i in [lo, hi]:
                inputs = []
                for k, (ws, cs, wt) in sim._tent.items():
                    p = sim.plates[k]
                    for r in np.flatnonzero(ws == i):
                        for j in np.unique(cs[r]):
                            weight = wt[r, cs[r] == j].sum()
                            if weight > 0:
                                inputs.append((p.id, int(j), round(float(weight), 3), float(p.thick[j]),
                                               float(p.sed[j]), int(p.under[j])))
                print('node', i, 'inputs', inputs, 'pre z', round(z[i]),
                      {k: round(float(a[i]), 7) for k, a in columns.items()})
            return result

        with ExitStack() as stack:
            for k, v in dict(merge=combine, step=assigned, _rift=stretched,
                             _funded_flow=flowed, _erode=surface).items():
                stack.enter_context(patch.object(sim, k, v))
            ret = original(sim, hosts, stage, age)
        st = sim.state()
        t = st['crust_thickness_m']
        i = int(t.argmin())
        print('committed minimum', i, float(t[i]), 'continental', bool(st['continental'][i]),
              'sed', float(st['sediment_m'][i]), 'z', float(st['elevation_m'][i]),
              'material', lowest(sim.plates), flush=True)
        return ret

    with patch.object(d, 'drive', traced):
        d.verify(root, folder, age, stop)


if __name__ == '__main__':
    for age, stop in [(85, 75), (51, 49), (10, 0)]:
        audit(Path(sys.argv[1]), sys.argv[2], age, stop)
