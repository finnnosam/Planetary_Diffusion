"""Try the exposed area transfers at one ordinary, free-motion Earth merger."""
import json
from pathlib import Path
import sys
from unittest.mock import patch

import numpy as np

sys.path.insert(0, str(Path(__file__).resolve().parents[1]/'precheck-p195-trapping'))
sys.path.insert(0, str(Path(__file__).resolve().parents[1]/'precheck-p200-hidden'))
import layers
from high import CELL, SITE, resume, monitor, erosion_peak
from scripts import earth_forced, plate_checkpoint
from scripts.earth_drift import snapshot
from scripts.plate_origins import FIELDS


def family(root, folder, cache):
    series = json.loads((root/'historical/seed0/history.json').read_text())['series']
    path = cache/'restart-003.npz'
    if not path.exists():
        sim = resume(root, folder, 10)
        cache.mkdir(exist_ok=True)
        for age in range(9, 2, -1):
            sim.step()
            st = sim.state()
            assert dict(**monitor(sim, st), **erosion_peak(sim, st)) == series[250-age]
        plate_checkpoint._write(sim, path, earth_forced._identity(root))
        print('verified common history through 3 Ma', flush=True)
        del sim
    for mode in ('original', 'capacity', 'dual'):
        sim = resume(root, cache, 3)
        st = sim.state()
        assert dict(**monitor(sim, st), **erosion_peak(sim, st)) == series[247]
        case(sim, root, folder, mode, series)
        del sim


def case(sim, root, folder, mode, series):
    ordinary, merge, erode = sim._merge_shares, sim.merge, sim._erode
    seen = []

    def shares(small, k, j, free, big):
        sh, take = ordinary(small, k, j, free, big)
        assert (small.id, big.id, sim.t) == (39, 13, -2.)
        assert len(k[k == SITE]) == 1 and not big.mask[SITE] and j[k == SITE][0] == 6304
        record = layers.exposed(sim, small, k, j, big, sh, mode)
        print(mode, 'proposal', record, flush=True)
        seen.append(record)
        return sh, take

    def weld(big, small):
        v, s = sim.continental_volume(), sim.continental_sediment_volume()
        merge(big, small)
        error = max(abs(sim.continental_volume()/v-1.), abs(sim.continental_sediment_volume()/s-1.))
        print(mode, 'merge relative residual', error, 'receiver', big.thick[SITE], big.sed[SITE])
        assert error < 1.e-6

    def inspect(th):
        before = sim.world['thick'][CELL]
        cover = sim.world['sed'][CELL]
        cut, ds = erode(th)
        z = sim.z_last
        row.update(before=float(z.max()), excess=float(np.maximum(z-8850., 0.)@sim.g.area/1.e9),
                   cut=float(-cut.min()), erosion=float(-np.minimum(cut, 0.)@sim.g.area/1.e9),
                   assembly=float(before), change=float(th[CELL]-before), cover=float(cover), ds=float(ds[CELL]))
        return cut, ds

    with patch.object(sim, '_merge_shares', shares), patch.object(sim, 'merge', weld), patch.object(sim, '_erode', inspect):
        for age in range(2, -1, -1):
            row = {}
            sim.step()
            st = sim.state()
            z = st['elevation_m']
            row.update(high=float(z.max()), node=int(z.argmax()), focus=float(z[CELL]), towers=int((z > 8850.).sum()),
                       minimum=float(st['crust_thickness_m'].min()),
                       material=max(float(p.thick[p.mask].max(initial=0.)) for p in sim.plates))
            print(mode, age, {k: round(v, 4) for k, v in row.items()}, flush=True)
            assert row['minimum'] > 0.
            if mode == 'original':
                assert dict(**monitor(sim, st), **erosion_peak(sim, st)) == series[250-age]
                if age > 0:
                    ref = resume(root, folder, age).state()
                    for k in ref:
                        np.testing.assert_array_equal(st[k], ref[k], err_msg=k)
                else:
                    with np.load(snapshot(root/'historical', 0, age)) as ref:
                        for k in FIELDS:
                            np.testing.assert_array_equal(st[k], ref[k], err_msg=k)
    assert len(seen) == 1


if __name__ == '__main__':
    family(Path(sys.argv[1]), sys.argv[2], Path(sys.argv[1]).resolve()/sys.argv[3])
