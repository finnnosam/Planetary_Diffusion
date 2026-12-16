"""Replay the handover and the present from verified pass 211 physical checkpoints."""
import csv
import json
from pathlib import Path
import sys

import numpy as np

from scripts.earth_windows import digest, water
from scripts import earth_forced as forced
from planet_grid.paths import OUTPUTS
from planet_grid.sphere_graph import CubeSphere
from planet_tectonics.params import RIDGE
sys.path.insert(0, str(Path(__file__).resolve().parent.parent/'precheck-p212-boundaries'))
from measure import Edges, coords, near, reference, scores

ROOT = OUTPUTS/'earth-response-211'
OUT = OUTPUTS/'earth-motion-214'


def write(name, rows):
    with (OUT/name).open('w', newline='') as f:
        writer = csv.DictWriter(f, fieldnames=rows[0])
        writer.writeheader()
        writer.writerows(rows)


def compare(e, g, target, owner):
    src, sim = e.trace(target), e.trace(owner)
    d = near(g, e.mid[sim], e.mid[src])
    x, y = coords(e.mid[sim]).T
    patch = (x >= 10) & (x < 120) & (y >= -75) & (y < -35)
    return dict(south_far=e.km[sim[patch & (d > 250)]].sum(), **scores(e.km[sim], d, 'sim'),
                **scores(e.km[src], near(g, e.mid[src], e.mid[sim]), 'ref'))


def run():
    root = ROOT/'physical'
    hashes = {r['age']: r['hash'] for r in map(json.loads, (root/'response.jsonl').read_text().splitlines())}
    e = Edges(CubeSphere(217))
    rows = []
    OUT.mkdir(exist_ok=True)
    for age in (200, 2):
        sim, hosts = forced.resume(root, age)
        assert digest(sim.state()) == hashes[age]
        sim.parent_frame = 'retain'
        sim.advect_domains = True
        g = sim.g
        for t in (age-1,age-2):
            hosts, stats = forced.drive(sim, hosts, root/'stages', t+1)
            target = forced.load_stage(root/'stages', t, g)[0] if t else reference(g, 0)[0]
            np.testing.assert_allclose(water(sim),sim.p['water_volume_km3'],rtol=1.e-7)
            ix = e.trace(target)
            tr = sim.trench
            ridges = sim.btype == RIDGE
            for kind, owner in [('motion', sim.owner), ('material', sim.material_owner)]:
                row = dict(age=t, kind=kind, **compare(e,g,target,owner), trenches=tr.sum(),
                           trench_far=(near(g, g.xyz[tr], e.mid[ix]) > 250).sum(),
                           ridge_far=(near(g, g.xyz[ridges], e.mid[ix]) > 250).sum())
                rows.append(row)
                print(t,kind,*(round(row[k],2) for k in ('south_far','sim_within100','ref_within100','trench_far','ridge_far')), flush=True)
    write('branches.csv',rows)


if __name__ == '__main__':
    run()
