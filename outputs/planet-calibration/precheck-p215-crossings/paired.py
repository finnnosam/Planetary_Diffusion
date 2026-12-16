"""Run three independent pending ledgers on the same material losses from a verified history."""
import copy
import json
import sys
from types import SimpleNamespace
from unittest.mock import patch

import numpy as np

from audit import ROOT, OUTPUTS, BASE, OUT, Edges, CubeSphere, near, reference, forced, digest, write, ss
from scripts import historical_start

RULES = ('domain','material','burial')


def observe_finish(fn, sim):
    values = {}
    def capture(frame, event, arg):
        if event == 'return' and frame.f_code is fn.__code__:
            values.update(frame.f_locals)
    old = sys.getprofile()
    sys.setprofile(capture)
    try:
        fn(sim)
    finally:
        sys.setprofile(old)
    return values


class Source:
    """Archived E3 resolved converging subduction samples, separate from the live classifier."""
    def __init__(self):
        with np.load(OUTPUTS/'planet-calibration/precheck-p49-e3/trenches.npz') as z:
            self.t, self.xyz, self.conv = (z[k] for k in ('t','xyz','conv_mm_yr'))

    def distance(self, g, pos, age):
        d = np.full(len(pos),np.nan)
        for t in np.unique(age):
            sel = age == t
            valid = (self.t == t) & (self.conv > 0.)
            if valid.any():
                d[sel] = near(g,pos[sel],self.xyz[valid])
        return d


def score(sim, fields, source, e, root, t):
    g = sim.g
    gone = fields['gone']
    node = fields['node'][gone]
    a = forced.load_stage(root/'stages', t+1,g)[0]
    b = forced.load_stage(root/'stages', t,g)[0] if t else reference(g, 0)[0]
    dist = near(g, g.xyz[node], e.mid[np.union1d(e.trace(a),e.trace(b))])
    accepted = fields['accepted'][gone]
    kind = fields['source'][gone]
    crossing = fields['cell'][gone]
    mass = fields['removed']/1.e18
    # At last free the trench is from the previous step, even though burial starts this step.
    date = -fields['entry'][gone] + (kind == 1)
    check = np.full(len(node),np.nan)
    check[accepted] = source.distance(g,g.xyz[crossing[accepted]], date[accepted])
    assert np.isfinite(check[accepted]).all()
    removed_dist = source.distance(g,g.xyz[node], np.full(len(node),t))
    def total(mask):
        return float(mass[mask].sum())
    assert np.isclose(total(accepted), sim.slab_supply['matched_kg']/1.e18)
    rows = []
    for region, mask in [('near',dist<=250),('far',dist>250)]:
        rows.append(dict(age=t, region=region, total=total(mask), matched=total(mask & accepted),
                         intermediate=total(mask & (kind==4)), earlier=total(mask & accepted & (date>t)),
                         supported=total(mask & (check<=250)), remote=total(mask & (check>250)),
                         unresolved_close=total(mask & ~accepted & (removed_dist<=250)),
                         unresolved_far=total(mask & ~accepted & (removed_dist>250))))
    return rows, (mass, accepted, check)


def run(folder, windows):
    root = ROOT/'physical'
    records = json.loads((root/folder/'response.json').read_text())
    e = Edges(CubeSphere(217))
    source = Source()
    rows, gains = [], []
    original, transport = ss.finish, historical_start.advect_domains
    aliases = {}
    def move(g, departure, rotations, material, mapping):
        aliases.clear()
        aliases.update((k,v) for k,v in mapping.items() if k!=v)
        return transport(g, departure, rotations, material, mapping)

    def audit(sim):
        t = int(-sim.t)
        outcomes = {}
        for rule in RULES:
            # share the immutable inputs to finish. Outputs go to private, disposable records.
            shadow = copy.copy(sim)
            shadow.mantle = SimpleNamespace(flow=SimpleNamespace(record=SimpleNamespace(deposit=lambda *a:None)))
            shadow.crossing_rule = rule
            shadow._crossing_aliases = aliases.copy()
            if rule in memory:
                shadow._slab_pending,shadow._front_aliases = memory[rule]
            fields = observe_finish(original,shadow)
            memory[rule] = shadow._slab_pending,getattr(shadow,'_front_aliases',None)
            result, outcomes[rule] = score(shadow,fields,source,e,root,t)
            for r in result:
                rows.append(dict(start=age,rule=rule,**r))
        mass, control, _ = outcomes['domain']
        for rule in RULES[1:]:
            same, ok, check = outcomes[rule]
            np.testing.assert_array_equal(same,mass)
            gains.append(dict(age=t, rule=rule, added=mass[ok & ~control].sum(), lost=mass[control & ~ok].sum(),
                              supported=mass[(check<=250) & ~control].sum()))
        original(sim)
        print(folder,t,*(round(mass[ok].sum()/mass.sum()*100,2) for _,ok,_ in outcomes.values()),flush=True)

    def check(sim, hosts, state):
        row = records[250+int(sim.t)]
        assert digest(state) == row['hash']
        assert sim.slab_supply == row['supply']
        assert sim.mantle.flow.record.deposited_kg == row['deposited']

    with patch.object(ss,'finish',audit), patch.object(historical_start,'advect_domains',move):
        for age,until in windows:
            memory = {}
            forced.verify(root,folder,age,until,observe=check)
    write(folder+'-paired.csv',rows)
    write(folder+'-gains.csv',gains)


if __name__ == '__main__':
    if len(sys.argv)==1:
        run(BASE,[(2,0),(40,34),(200,194)])
    else:
        run(sys.argv[1],[(6,0)])
