"""Paired development check. Run each arm in a fresh process with two threads."""
import csv
from pathlib import Path
import sys

import numpy as np
from planet_grid.sphere_graph import CubeSphere
from planet_tectonics.plates import PlateSim


def watch(s, state):
    z = state['elevation_m']
    dyn = state['dynamic_topography_m']
    dep, held, out = state['slab_record_kg']
    assert np.isfinite(z).all() and np.isfinite(dyn).all()
    assert np.isfinite(s.mantle.flow.H).all() and np.isclose(dep, held+out)
    water = np.maximum(-z, 0)@s.g.area/1.e9
    assert np.isclose(water, s.p['water_volume_km3'])
    row = dict(t=s.t, water=water, peak=z.max(), sea=s.sea_level, slab=held,
               dyn_rms=np.sqrt(np.average(dyn**2, weights=s.g.area)),
               flow=np.linalg.norm(s.mantle.flow.H), new=s.new_crust.sum(),
               detached=s.detached_area()/s.g.area.sum(), plates=len(s.plates))
    if s.t > -250 and s.p['claim_rule'] == 'local':
        c = s.ocean_coverage
        assert np.isclose(c['exposed_m2']+c['missing_m2'], c['world_m2'])
        row.update(missing=c['missing_m2']/1.e6, **s.contact_stats)
    return row


if __name__ == '__main__':
    rule = sys.argv[1]
    s = PlateSim(CubeSphere(217), seed=1059, params=dict(threads=2, claim_rule=rule))
    first = watch(s, s.state())
    print(first, flush=True)
    with Path(__file__).with_name((sys.argv[2] if len(sys.argv)>2 else rule)+'.csv').open('w', newline='') as f:
        for k in range(250):
            s.step()
            row = watch(s, s.state())
            if k == 0:
                writer = csv.DictWriter(f, fieldnames=row)
                writer.writeheader()
                writer.writerow(first)
            writer.writerow(row)
            f.flush()
            if s.t % 25 == 0:
                print(row, flush=True)
