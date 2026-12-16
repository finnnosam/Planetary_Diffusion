"""Read the unchanged default history at the sites and retain only selected mantle loads."""
import time
import numpy as np

from sites229 import OUT, inputs
from run228 import ROOT, forced, win
from maps228 import history
from planet_grid.fields import nearest_nodes
from planet_tectonics.lithosphere import elevation_term, submerged_increment

LOADS = {200,195,190,145,140,138,128,121,116,106,101,104,99,76}


def sample(sim,tr,t):
    g,p,w = sim.g,sim.p,sim.world
    sea,s0 = sim.sea_level,sim.loading_sea_level
    ok = tr['key'][t]>=0
    j = nearest_nodes(g,np.where(ok[:,None],tr['pos'][t],[1.,0.,0.]))
    ground = sim._surface[1][j]+sea
    np.testing.assert_allclose(ground[ok],tr['ground'][t,ok],rtol=0,atol=.002)
    dyn = sim.dyn[j]
    flow = sim.mantle.flow
    air = flow.h_air[j]
    swell = sim.mantle.swells(sim.t)[j]
    dl = np.where(w['cont'][j],elevation_term(sim.t-w['therm'][j],p),0.)
    thermal = -submerged_increment(ground-s0,-dl,p)
    base = ground-dyn-thermal
    def solve(h):
        z = base+h+submerged_increment(base+h-s0,dl,p)
        return z
    np.testing.assert_allclose(solve(dyn),ground,atol=1.e-7,rtol=0)
    if t in LOADS:
        r = flow.record
        k = r.z>=flow.z_cut
        np.savez_compressed(OUT/f'load-{t:03}.npz',pos=r.pos[k],mass=r.mass[k],
                            z=r.z[k],born=r.born[k],H=flow.H)
    return dict(ground=ground,nodes=j,base=base,thermal=thermal,air=air,swell=swell,
                wet=dyn-air-swell,no_slab=solve(swell),no_extra=solve(swell+air),
                cont=w['cont'][j],thick=w['thick'][j],sed=w['sed'][j])


def replay():
    start = time.monotonic()
    tr = inputs()[1]['lagged']
    expected = {r['age']:r['digest'] for r in history('lagged')}
    sim,hosts,short = win.start(ROOT)
    sim.network_rule = forced.DEFAULT_NETWORK_RULE
    sim.advect_domains = True
    sim.parent_frame = 'retain'
    sim.crossing_rule = 'material'
    assert sim.network_rule=='persist' and sim.p['mantle_water_rule']=='lagged'
    assert sim.p['thermal_water_rule']=='below'
    rows = []
    for t in range(250,75,-1):
        if t<250:
            hosts,_ = win.advance(sim,hosts,short,t+1,ROOT)
        win.water(sim)
        assert win.digest(sim.state())==expected[t],t
        if t<250:
            rows.append(sample(sim,tr,t))
        if t%10==0 or t in (249,76):
            print(t,round(time.monotonic()-start,1),flush=True)
        if t in (190,128,116,99,76):
            np.savez_compressed(OUT/'terms.npz',ages=np.arange(249,t-1,-1),
                                **{k:np.stack([r[k] for r in rows]) for k in rows[0]})


if __name__=='__main__':
    replay()
