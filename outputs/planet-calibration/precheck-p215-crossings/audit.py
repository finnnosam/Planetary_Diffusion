"""Trace real losses and candidate pairs on verified prescribed histories."""
import csv
import json
from pathlib import Path
import sys
from unittest.mock import patch

import numpy as np

sys.path.insert(0, str(Path(__file__).resolve().parent.parent/'precheck-p214-domains'))
from branch import ROOT, Edges, CubeSphere, near, reference, forced, digest
from planet_grid.paths import OUTPUTS
from planet_tectonics import slab_supply as ss
from planet_tectonics.mantle_flow import thermal_mass_excess

OUT = OUTPUTS/'earth-crossings-215'
BASE = 'contacts-214'
TRIAL = 'burial-215-full'


def write(name, rows):
    OUT.mkdir(exist_ok=True)
    with (OUT/name).open('w', newline='') as f:
        w = csv.DictWriter(f, fieldnames=rows[0])
        w.writeheader()
        w.writerows(rows)


def run(folder, ages):
    root = ROOT/'physical'
    e = Edges(CubeSphere(217))
    finish = ss.finish
    rows = []
    records = json.loads((root/folder/'response.json').read_text())

    def audit(sim):
        fields = {}
        def capture(frame, event, arg):
            if event == 'return' and frame.f_code is finish.__code__:
                fields.update(frame.f_locals)
        old = sys.getprofile()
        sys.setprofile(capture)
        try:
            finish(sim)
        finally:
            sys.setprofile(old)
        g, p = sim.g, sim.p
        t = int(-sim.t)
        down, site, born, node, previous, gone, fresh = (fields[k] for k in
            ('down','site','born','node','previous','gone','fresh'))
        kin, mat = sim.owner[node], sim.material_owner[node]
        a = forced.load_stage(root/'stages', t+1, g)[0]
        b = forced.load_stage(root/'stages', t, g)[0] if t else reference(g, 0)[0]
        dist = near(g, g.xyz[node], e.mid[np.union1d(e.trace(a),e.trace(b))])
        mass = g.area[site]*thermal_mass_excess(sim.t-born, p['rho_mantle'],p['rho_water'])
        def check(table, at, donor, host):
            cells, lo, hi, rate, _ = fields[table]
            _, ds, reach = ss.match_trenches(g, at, donor, host, cells,lo,hi,rate,p['dt_myr'])
            return ds <= reach
        def matched(donor, host):
            return (fresh & check('last', previous, donor,host)) | check('front',node,donor,host)
        k = matched(down,kin)
        m = matched(down,mat)
        rev = matched(mat,down)
        for what, use in [('fresh', fresh), ('gone',gone)]:
            for zone, within in [('near',dist <= 250), ('far',dist > 250)]:
                sel = use & within
                row = dict(age=t, folder=folder, event=what, region=zone, count=int(sel.sum()))
                for label, ok in [('total',sel), ('self_pair',kin==down), ('same_over',kin==mat),
                                  ('kin',k), ('mat',m), ('gain',m & ~k), ('loss',k & ~m),
                                  ('reverse_only',rev & ~k & ~m), ('booked',fields['cell']>=0)]:
                    row[label] = float(mass[sel & ok].sum()/1e18)
                rows.append(row)
                print(t,what,zone,*(round(v,2) for v in list(row.values())[5:]),flush=True)

    def observe(sim, hosts, state):
        assert digest(state) == records[250+int(sim.t)]['hash']
    print('age event region total self same kin mat gain loss reverse booked')
    with patch.object(ss, 'finish', audit):
        for age in ages:
            forced.verify(root,folder,age,age-2,observe=observe)
    write(folder+'-audit.csv', rows)


if __name__ == '__main__':
    run(sys.argv[1] if len(sys.argv)>1 else BASE, [2,40,200])
