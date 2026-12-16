"""Locate modern removed oceanic columns on exact physical replays, without changing the solver."""
import json
import sys
from unittest.mock import patch

import numpy as np

from branch import ROOT, OUT, Edges, CubeSphere, near, reference, forced, digest, write
from planet_tectonics import slab_supply


def run():
    root = ROOT/'physical'
    e = Edges(CubeSphere(217))
    finish = slab_supply.finish
    rows = []

    def audit(sim):
        # Read the actual masks and masses at return. Avoid copying the crossing algorithm.
        fields = {}
        def capture(frame, event, arg):
            if event == 'return' and frame.f_code is finish.__code__:
                fields.update(frame.f_locals)
        previous = sys.getprofile()
        sys.setprofile(capture)
        try:
            finish(sim)
        finally:
            sys.setprofile(previous)
        t = int(-sim.t)
        g = sim.g
        gone = fields['gone']
        mass = fields['removed']
        ok = fields['accepted'][gone]
        node = fields['node'][gone]
        np.testing.assert_allclose(mass[ok].sum(), sim.slab_supply['matched_kg'])
        a = forced.load_stage(root/'stages', t+1, g)[0]
        b = forced.load_stage(root/'stages', t, g)[0] if t else reference(g, 0)[0]
        dist = near(g, g.xyz[node], e.mid[np.union1d(e.trace(a),e.trace(b))])
        for name, sel in [('near',dist <= 250), ('far',dist > 250)]:
            rows.append(dict(folder=folder, age=t, location=name, count=int(sel.sum()),
                             removed=mass[sel].sum(), matched=mass[sel & ok].sum(),
                             unmatched=mass[sel & ~ok].sum()))
            print(folder, t, name, int(sel.sum()), round(mass[sel].sum()/1e18,2),round(mass[sel & ok].sum()/1e18,2))

    for folder in ('forced', 'contacts-214'):
        records = ([json.loads(line) for line in (root/'response.jsonl').read_text().splitlines()]
                   if folder == 'forced' else json.loads((root/folder/'response.json').read_text()))
        def observe(sim, hosts, state):
            assert digest(state) == records[250+int(sim.t)]['hash']
        with patch.object(slab_supply, 'finish', audit):
            forced.verify(root,folder,2,0,observe=observe)
    write('losses.csv', rows)


if __name__ == '__main__':
    run()
