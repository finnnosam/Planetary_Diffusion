"""Read-only replay and solver contact checks, including two-stage and unassigned-area exclusions."""
import argparse
import json
import numpy as np

from branch import ROOT, OUT, Edges, CubeSphere, compare, near, reference, forced, digest, water, RIDGE
from planet_grid.paths import OUTPUTS


def replay(e, mode, age):
    root = ROOT/mode
    data = []

    def observe(sim, hosts, state):
        g, t = sim.g, int(-sim.t)
        water(sim)
        target = forced.load_stage(root/'stages', t, g)[0] if t else reference(g, 0)[0]
        prior = forced.load_stage(root/'stages', t+1, g)[0]
        ix = e.trace(target)
        previous = e.trace(prior)
        current = e.trace(sim.owner)
        baseline = e.mid[previous]
        active = np.flatnonzero(sim.btype != 0)
        dist = near(g, g.xyz[active], e.mid[ix])
        outside = dist > 250
        if not t:
            with np.load(OUTPUTS/'earth-boundaries-212/reference/000.npz') as z, np.load(root/'stages/001.npz') as old:
                gaps = (z['owner'] < 0) | (old['owner'] < 0)
            baseline = np.vstack((baseline, g.xyz[gaps]))
        outside[outside] = near(g, g.xyz[active[outside]], baseline) > 250
        row = dict(mode=mode, age=t, hash=digest(state), **compare(e, g, target, sim.owner))
        row['far_both_km'] = e.km[current[(near(g, e.mid[current], e.mid[ix]) > 250)
                                          & (near(g, e.mid[current], e.mid[previous]) > 250)]].sum()
        assert not np.any(sim.trench & (sim.btype == 0))
        for k, mask in [('classified', sim.btype != 0), ('ridge', sim.btype == RIDGE), ('trench', sim.trench)]:
            row[k] = int(mask.sum())
            row[k+'_far'] = int((mask[active] & (dist > 250)).sum())
            row[k+'_interior'] = int((mask[active] & outside).sum())
        print(mode,t, *(round(row[k], 2) for k in ('sim_within250','far_both_km','south_far','trench_far','trench_interior')))
        data.append(row)
    forced.verify(root, 'contacts-214', age, age-2, observe=observe)
    (OUT/f'verify-{mode}-{age}.json').write_text(json.dumps(data, allow_nan=False))


def run(ages):
    e = Edges(CubeSphere(217))
    for mode in ('measured', 'physical'):
        for age in ages:
            replay(e, mode, age)
        if 2 in ages:
            hashes = {r['age']:r['hash'] for r in json.loads((ROOT/mode/'contacts-214/response.json').read_text())}
            for age in (200,40,2):
                for row in json.loads((OUT/f'verify-{mode}-{age}.json').read_text()):
                    assert row['hash'] == hashes[row['age']]


if __name__ == '__main__':
    parser = argparse.ArgumentParser()
    parser.add_argument('ages', type=int, nargs='*', default=[200,40,2])
    run(parser.parse_args().ages)
