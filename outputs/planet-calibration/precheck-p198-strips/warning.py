"""Trace a recorded height warning from the prescribed transfer to the committed site."""
import json
from pathlib import Path
import sys
from unittest.mock import patch

import numpy as np

from planet_grid.sphere_graph import CubeSphere
from scripts import earth_forced as driver


def saved(root, folder, age):
    with np.load(root/folder/f'{age:03}.npz') as d:
        z = d['elevation_m']
        g = CubeSphere(217)
        node = int(z.argmax())
        around = g.nbr[node]
        x, y, u = g.xyz[node]
        print(root.name, age, 'Ma high, node, plate, latitude/longitude', z[node], node, d['plate_id'][node],
              np.degrees(np.arcsin(u)), np.degrees(np.arctan2(y, x)))
        print('count and area km² above 8850', int((z > 8850.).sum()), g.area[z > 8850.].sum()/1.e6,
              'neighbours', z[around[around >= 0]].round(1))
        return node, int(d['plate_id'][node])


def trace(root, folder, start, age):
    rows = [json.loads(s) for s in (root/folder/'history.jsonl').read_text().splitlines()]
    node, target = saved(root, folder, age)
    original = driver.drive

    def run(sim, hosts, stage, departure):
        if departure != age+1:
            return original(sim, hosts, stage, departure)
        profiles = {}
        values = {}
        merge, carry = sim.merge, sim._carry_hidden
        transfer, after, erode = driver.transfer, sim._subduction_thickening, sim._erode

        def profile(name):
            for plate in sim.plates:
                if plate.id == target:
                    profiles[name] = plate.thick.copy(), plate.sed.copy(), plate.mask.copy()

        def meld(big, small):
            profile(f'before merge {small.id} into {big.id}')
            merge(big, small)
            profile(f'after merge {small.id} into {big.id}')

        def hidden(small):
            profile(f'before hidden {small.id}')
            carry(small)
            profile(f'after hidden {small.id}')

        def move(s, mapping, labels, vectors):
            print('original hosts', {k: p.id for k, p in mapping.items() if p.id == target})
            new, stats = transfer(s, mapping, labels, vectors)
            profile('after transfers')
            print('retired', stats['retired'], 'hosts', {k: p.id for k, p in new.items() if p.id == target})
            return new, stats

        def band(th):
            values['after_flow_rift'] = float(th[node])
            return after(th)

        def surface(th):
            w = sim.world
            k = sim.owner_slot[node]
            pl = sim.plates[k]
            assert pl.id == target
            ws, cs, wt = sim._tent[k]
            row, = np.flatnonzero(ws == node)
            sites = np.unique(cs[row, wt[row] > 0.])
            weights = np.array([wt[row, cs[row] == j].sum() for j in sites])
            print('contributors on', pl.id, sites, weights)
            for label, (crust, sediment, live) in profiles.items():
                print(label, 'active, crystalline and sediment', live[sites], crust[sites], sediment[sites])
            np.testing.assert_allclose([weights@pl.thick[sites], weights@pl.sed[sites]],
                                       [w['thick'][node], w['sed'][node]], rtol=1.e-10, atol=1.e-7)
            cut, sed = erode(th)
            values.update(read=float(w['thick'][node]), sediment=float(w['sed'][node]),
                          pre_cut=float(th[node]), pre_height=float(sim.z_last[node]),
                          cut=float(cut[node]), sediment_delta=float(sed[node]))
            return cut, sed

        with (patch.object(sim, 'merge', meld), patch.object(sim, '_carry_hidden', hidden),
              patch.object(driver, 'transfer', move), patch.object(sim, '_subduction_thickening', band),
              patch.object(sim, '_erode', surface)):
            result = original(sim, hosts, stage, departure)
        state = sim.state()
        values.update(final=float(sim.world['thick'][node]), final_sediment=float(sim.world['sed'][node]),
                      height=float(state['elevation_m'][node]))
        print('site at end', node, values, flush=True)
        np.testing.assert_allclose([values['pre_cut']+values['cut'], values['sediment']+values['sediment_delta']],
                                   [values['final'], values['final_sediment']], rtol=1.e-10, atol=1.e-6)
        assert values['height'] == rows[250-age]['peak']
        return result

    with patch.object(driver, 'drive', run):
        driver.verify(root, folder, start, age-1)
    for t in range(age+2, age-3, -1):
        r = rows[250-t]
        print(t, r['peak'], r['before_erosion']['peak_m'], r['retired'])


if __name__ == '__main__':
    if sys.argv[1] == 'compare':
        for code in ['193', '198', '198-coupled', '198-reserve', '195']:
            saved(Path('outputs/earth-motion-'+code), 'complete' if code == '193' else 'forced', int(sys.argv[2]))
    else:
        trace(Path(sys.argv[1]), sys.argv[2], int(sys.argv[3]), int(sys.argv[4]))
