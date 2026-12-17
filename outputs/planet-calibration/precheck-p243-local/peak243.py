"""Replay the fresh baseline peak and keep the pre-merger state for attribution."""
import json
from pathlib import Path
import sys

import numpy as np
from planet_grid.sphere_graph import CubeSphere
from planet_tectonics.plates import PlateSim
from scripts import plate_checkpoint

HERE = Path(__file__).resolve().parent


def trace(root):
    data = json.loads((Path(root)/'defaults/seed1001/stats.json').read_text())
    g = CubeSphere(217)
    s = PlateSim(g, seed=1001, params=dict(threads=2))
    assert json.loads(json.dumps(s.p)) == data['params_effective']
    for k in range(210):
        if k:
            s.step()
        state = s.state()
        z = state['elevation_m']
        assert z.max() == data['series'][k]['max_elevation_m'], k
        if s.t in (-45, -44):
            plate_checkpoint.save(s, HERE/f'before{int(s.t)}.npz')
        if s.t % 25 == 0 or s.t >= -45:
            i = z.argmax()
            print(s.t, i, g.xyz[i], {q:state[q][i].item() for q in (
                'plate_id', 'elevation_m', 'dynamic_topography_m', 'crust_thickness_m',
                'tectonic_thickening_m', 'sediment_bulk_m', 'boundary_type')}, flush=True)


if __name__ == '__main__':
    trace(sys.argv[1])
