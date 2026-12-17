"""Branch only the 228 Ma step at the documented hole. Measure donor and receiver together."""
import json
from unittest.mock import patch
import numpy as np

from planet_tectonics import composition
from verify231 import OUT, ROOT, initializer, forced, win, save


def run():
    h = {r['age']:r for r in map(json.loads,(OUT/'lagged/history.jsonl').read_text().splitlines())}
    sim,meta = initializer(ROOT)
    forced.configure_motion(sim)
    sim.conserve_refills = False
    hosts = dict(zip(meta['initial_ids'],sim.plates,strict=True))
    short = forced.rotations(meta['initial_ids'])
    j = 50806
    rows = []
    original = composition.spread_columns
    original_arc = sim._backarc_strips

    def strips():
        pl = next(p for p in sim.plates if p.id == 13)
        assert pl.mask[j] and rows[0]['field'] == 'thick'
        initial = float(pl.thick[j])
        arrival = 0.
        for i,f,V in sim.backarc_steps:
            k = sim.owner_slot[i]
            if sim.plates[k] is pl and sim._claim_idx[k,f] == j:
                arrival += V/sim.g.area[j]
        original_arc()
        np.testing.assert_allclose(pl.thick[j], initial+arrival, rtol=1.e-6)
        np.testing.assert_allclose(rows[0]['before']+arrival,71502.92,rtol=1.e-6)
        print('Refill',initial,'backarc',arrival,'final',pl.thick[j],flush=True)

    def observe(pl,dst,src,area):
        if pl.id != 13 or j not in dst:
            return original(pl,dst,src,area)
        donor = src[dst == j].item()
        ix = np.r_[donor,dst[src == donor]]
        before = {k:float(getattr(pl,k)[donor]) for k in forced.COLUMNS}
        original(pl,dst,src,area)
        for k,v in before.items():
            initial = v*area[donor]
            new = getattr(pl,k)[ix]@area[ix]
            np.testing.assert_allclose(new,initial,rtol=1.e-6)
            rows.append(dict(field=k,donor=donor,destination=j,before=v,after=getattr(pl,k)[j],
                             initial_km3=initial/1.e9,copy_km3=v*area[ix].sum()/1.e9,shared_km3=new/1.e9))

    for t in range(249,226,-1):
        sim.conserve_refills = t == 228
        if t == 228:
            sim._backarc_strips = strips
        with patch.object(composition,'spread_columns',observe):
            hosts,_ = win.advance(sim,hosts,short,t+1,ROOT)
        win.water(sim)
        if t > 228:
            assert win.digest(sim.state()) == h[t]['digest']
        if t == 228:
            del sim._backarc_strips
        if t == 227:
            node = h[t]['before_erosion']['node']
            result = dict(node=node,before=h[t]['before_erosion']['peak_m'],after=sim.z_last[node],
                          global_max=sim.z_last.max(),committed=sim._surface[1][node])
            print(result,flush=True)
            save(OUT/'refill-peak.csv',[result])
    save(OUT/'refill.csv',rows)


if __name__ == '__main__':
    run()
