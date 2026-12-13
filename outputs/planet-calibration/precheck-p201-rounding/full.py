"""Independent historical comparison after passing both restart tests. No production switch."""
from contextlib import ExitStack
import json
from pathlib import Path
import sys
from unittest.mock import patch

import numpy as np
from planet_tectonics.plates import PlateSim
from scripts import earth_forced as driver
from rounded import layers, paired, store

events = paired.events
ORDINARY = driver.drive


def trajectory(root, mode):
    rows, records, hidden = [], [], []
    reference = mode == 'original'
    if not reference:
        assert mode == 'both'
    folder = 'complete' if reference else 'rounded'
    path = Path(__file__).with_name('full-'+mode+'.json')

    def trace(sim, hosts, stage, age):
        volumes = sim.continental_volume(), sim.continental_sediment_volume()
        erode, merge, carry = sim._erode, sim.merge, PlateSim._carry_hidden
        row = dict(arrival=age-1, material=0.)
        rows.append(row)

        def maximum():
            value = max(float(p.thick[p.mask].max(initial=0.)) for p in sim.plates)
            row['material'] = max(value, row['material'])

        def joined(big, small):
            merge(big, small)
            maximum()

        def measure(th):
            cut, ds = erode(th)
            z = sim.z_last
            row.update(high=float(z.max()), node=int(z.argmax()), cut=float(-cut.min()),
                       eroded=float(-np.minimum(cut, 0.)@sim.g.area/1.e9),
                       excess=float(np.maximum(z-8850., 0.)@sim.g.area/1.e9))
            return cut, ds

        def transfer(sim, hosts, labels, vectors):
            if reference:
                result = paired.direct.ORDINARY(sim, hosts, labels, vectors)
            else:
                result = events.apply(sim, hosts, labels, vectors, records, True)
            maximum()
            return result

        def remap(sim, small, k, j, big, sh, active):
            return layers.exposed(sim, small, k, j, big, sh, 'both')

        def buried(small):
            return layers.buried(sim, small, carry, hidden, 'both')

        def rounded(*args, **kwargs):
            return store(*args, **kwargs, enable=True)

        maximum()
        with ExitStack() as ctx:
            for obj, key, fn in [(driver, 'transfer', transfer), (sim, '_erode', measure), (sim, 'merge', joined)]:
                ctx.enter_context(patch.object(obj, key, fn))
            if not reference:
                ctx.enter_context(patch.object(sim, '_carry_hidden', buried))
                ctx.enter_context(patch.object(events, 'remap', remap))
                ctx.enter_context(patch.object(layers, 'check_plan', rounded))
            new, info = ORDINARY(sim, hosts, stage, age)
        maximum()
        st = sim.state()
        row.update(peak=float(st['elevation_m'].max()), minimum=float(st['crust_thickness_m'].min()),
                   crust=abs(info['crust_delta_km3']*1.e9/volumes[0]),
                   sediment=abs(info['sediment_delta_km3']*1.e9/volumes[1]),
                   mismatch=info['mismatch_pct'], moved=info['transfer_km2'])
        assert row['minimum'] > 0. and max(row['crust'], row['sediment']) < 1.e-6
        if not reference:
            info['experimental_assignment'] = 'pass-201'
        if row['arrival'] % 5 == 0:
            path.write_text(json.dumps(dict(steps=rows, records=records, hidden=hidden), allow_nan=False))
            print(mode, row['arrival'], 'Ma', row['high'], row['peak'], flush=True)
        return new, info

    with patch.object(driver, 'drive', trace):
        if reference:
            driver.verify(root, folder, 240)
        else:
            driver.run(root, folder)
            old = (root/'complete/history.jsonl').read_text().splitlines()
            new = (root/folder/'history.jsonl').read_text().splitlines()
            assert len(old) == len(new) == 251
            assert [json.loads(r) for r in old[:11]] == [json.loads(r) for r in new[:11]]
            for step in range(11):
                np.testing.assert_array_equal(np.load(root/'complete'/f'prefix{step}.npy'),
                                              np.load(root/folder/f'prefix{step}.npy'))
    assert [r['arrival'] for r in rows] == list(range(239, -1, -1))


def report():
    data = {mode: [json.loads(Path(__file__).with_name('full-'+mode+'.json').read_text())]
            for mode in ('original', 'both')}
    for mode, items in data.items():
        steps = items[0]['steps']
        assert len(steps) == 240
        for k in ('material', 'high', 'cut', 'peak'):
            print(mode, k, max((r[k], r['arrival']) for r in steps))
    paired.summarize(data)


if __name__ == '__main__':
    if sys.argv[1] == '--read':
        report()
    else:
        trajectory(Path(sys.argv[1]), sys.argv[2])
