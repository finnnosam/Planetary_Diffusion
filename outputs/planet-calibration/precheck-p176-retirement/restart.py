"""Replay a decade of the repaired solver including the saved full-resolution fields."""
import json
import sys

import numpy as np
from paired import DATA, ROOT, monitor, drive, trace, equirect_nodes, reduce_grid
from scripts.earth_forced import resume
from scripts.plate_origins import FIELDS, erosion_peak


def verify(age):
    folder = (DATA/'material-85').resolve()
    s, hosts = resume(ROOT, age, folder)
    assert s.follow_material and s.separate_grids and s.remnants
    rows = {int(-r['t']): r for r in map(json.loads, (folder/'history.jsonl').read_text().splitlines())}
    g = s.g
    near = g.xyz@g.xyz[56089] > np.cos(450e3/g.radius)
    idx = equirect_nodes(g, 720)
    measured = trace(s, near)
    for t in range(age, age-11, -1):
        stats = {}
        if t < age:
            hosts, stats = drive(s, hosts, ROOT/'stages', t+1)
        st = s.state()
        data = dict(**monitor(s, st), **stats, **measured, **erosion_peak(s, st),
                    sea=float(st['sea_level_m']), prior_m=float(s.z_last.max()))
        for k, v in data.items():
            assert v == rows[t][k], (t, k)
        if t % 10 == 0:
            with np.load(folder/f'{t}.npz') as saved:
                for k in FIELDS:
                    np.testing.assert_array_equal(saved[k], st[k])
                for k, v in [('z', st['elevation_m']), ('before', s.z_last), ('sed', st['sediment_m'])]:
                    np.testing.assert_array_equal(saved[k], reduce_grid(v[idx], 4))
            print('Verified', t, 'Ma')


if __name__ == '__main__':
    verify(int(sys.argv[1]))
