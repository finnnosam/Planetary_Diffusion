"""Verify new checkpoints, including actual crossing ledgers and the 83 Ma retirement step."""
import argparse
import json
from unittest.mock import patch

import numpy as np

from audit import ROOT, OUTPUTS, OUT, Edges, CubeSphere, near, reference, forced, digest, write
from scripts.historical_start import Driven
from scripts.earth_windows import water
from planet_tectonics.params import RIDGE


def replay(e, folder, age):
    root = ROOT/'physical'
    records = json.loads((root/folder/'response.json').read_text()) if (root/folder/'response.json').exists() else None
    rows = []
    columns = []
    erode = Driven._erode

    def profile(sim, thick):
        ret = erode(sim,thick)
        if sim.t == -83:
            for i in sorted({60849, int(np.argmax(sim.z_last))}):
                w = sim.world
                k = sim.owner_slot[i]
                pl = sim.plates[k]
                j = sim._claim_idx[k,i]
                columns.append(dict(node=i, kin=sim.owner[i], material=pl.id, site=j,
                                    slab_m=sim.mantle.flow.h_air[i], incoming_m=w['thick'][i],
                                    sediment_m=w['sed'][i], pre_thick_m=thick[i],
                                    pre_m=sim.z_last[i], eroded_m=ret[0][i], sediment_change_m=ret[1][i]))
        return ret

    def observe(sim, hosts, st):
        t, g = int(-sim.t), sim.g
        water(sim)
        if t==83:
            for r in columns:
                r.update(committed_m=st['elevation_m'][r['node']],final_thick_m=st['crust_thickness_m'][r['node']])
        row = dict(age=t, hash=digest(st), supply=sim.slab_supply, deposited=sim.mantle.flow.record.deposited_kg)
        if records:
            check(row,records)
        target = forced.load_stage(root/'stages',t,g)[0] if t else reference(g,0)[0]
        ix = e.trace(target)
        active = np.flatnonzero(sim.btype!=0)
        outside = near(g,g.xyz[active],e.mid[ix])>250
        row.update(trench=int(sim.trench.sum()),trench_far=int(sim.trench[active[outside]].sum()),
                   ridge_far=int((sim.btype[active[outside]]==RIDGE).sum()))
        if t == 0:
            prior = forced.load_stage(root/'stages',1,g)[0]
            with np.load(OUTPUTS/'earth-boundaries-212/reference/000.npz') as z, np.load(root/'stages/001.npz') as old:
                gaps = (z['owner'] < 0) | (old['owner'] < 0)
            both = np.vstack((e.mid[e.trace(prior)],g.xyz[gaps]))
            row.update(interior=int((near(g,g.xyz[active[outside]],both)>250).sum()))
        rows.append(row)

    with patch.object(Driven,'_erode',profile):
        forced.verify(root,folder,age,age-2,observe=observe)
    if columns:
        write(folder+'-spike.csv',columns)
    (OUT/f'{folder}-{age}.json').write_text(json.dumps(rows,allow_nan=False))


def check(row,records):
    expected = records[250-row['age']]
    for key in ('hash','supply','deposited'):
        assert expected[key]==row[key], (row['age'],key)


def run(ages):
    e=Edges(CubeSphere(217))
    OUT.mkdir(exist_ok=True)
    for folder in ('material-215-full','burial-215-full'):
        for age in ages:
            replay(e,folder,age)
        if 2 in ages:
            records=json.loads((ROOT/'physical'/folder/'response.json').read_text())
            for age in (200,85,40,6,2):
                for r in json.loads((OUT/f'{folder}-{age}.json').read_text()):
                    check(r,records)


if __name__=='__main__':
    parser = argparse.ArgumentParser()
    parser.add_argument('ages', type=int, nargs='*', default=[200,85,40,6,2])
    run(parser.parse_args().ages)
