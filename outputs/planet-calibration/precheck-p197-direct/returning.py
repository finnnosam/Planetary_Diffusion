"""Read the concentrated source at 78 Ma and account for the growth at the weld."""
from pathlib import Path
from unittest.mock import patch
import sys
import json

import numpy as np

import direct
from direct import d, geometry

NODE = 60192


def inspect(root, folder, mode):
    step = d.drive
    old = json.loads(Path(__file__).with_name('recurrence.json').read_text())[mode][1]

    def read(sim, hosts, stage, age):
        a, erode, merge = sim._merge_shares, sim._erode, sim.merge

        def observe(small, k, j, free, big):
            shares, live = a(small, k, j, free, big)
            val = shares['thick'][j]
            if val.size:
                take = ~live & small.cont[j] & big.cont[k]
                r = int((val+np.where(take, big.thick[k], 0.)).argmax())
                print('weld', age, small.id, big.id, 'max share', float(val.max()),
                      'max total at', int(k[r]), 'from', int(j[r]),
                      'inbound', float(val[r]), 'over', float(big.thick[k[r]]) if take[r] else 0.)
                if age == 79:
                    geometry(sim, small, k, j, shares, labels)
                    # Also account for the material node at the surface peak.
                    for q in np.flatnonzero(k == 49376):
                        part = {'thick': np.zeros(sim.g.size)}
                        part['thick'][j[q]] = val[q]
                        print('at 49376', int(j[q]), 'inbound', val[q], 'pre-existing',
                              float(big.thick[k[q]]) if take[q] else 0.)
                        geometry(sim, small, k, j, part, labels)
            return shares, live

        def joined(big, small):
            if age == 79:
                print('before 49376', bool(big.mask[49376]), float(big.thick[49376]))
            with patch.object(sim, '_merge_shares', observe):
                merge(big, small)
            if age == 79:
                print('after 49376', bool(big.mask[49376]), float(big.thick[49376]))
            k = int(np.where(big.mask, big.thick, 0.).argmax())
            print('after seam, stacking and hidden carry', big.id, k, float(big.thick[k]))

        def cut(th):
            result = erode(th)
            if age == 79:
                assert sim.z_last.argmax() == NODE
                print('peak', mode, sim.z_last[NODE], 'assembled', sim.world['thick'][NODE],
                      'thickness', th[NODE], 'cut', result[0][NODE])
                for slot, (ws, cs, wt) in sim._tent.items():
                    for row in np.flatnonzero(ws == NODE):
                        pl = sim.plates[slot]
                        for j in np.unique(cs[row, wt[row] > 0]):
                            print('donor', pl.id, j, float(wt[row, cs[row] == j].sum()),
                                  float(pl.thick[j]), float(pl.sed[j]))
            return result

        labels, _, _ = d.load_stage(stage, age, sim.g)
        with patch.object(sim, 'merge', joined), patch.object(sim, '_erode', cut):
            return step(sim, hosts, stage, age)

    with patch.object(d, 'drive', read):
        rows = direct.path(root, folder, 85, 75, mode)
    assert rows == old
    print('verified ten-step recurrence', mode)


if __name__ == '__main__':
    for mode in ('original', 'other'):
        inspect(Path(sys.argv[1]), sys.argv[2], mode)
