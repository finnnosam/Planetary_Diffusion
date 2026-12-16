"""Advance only loads already present at 42 Ma. No later slab supply in this diagnostic."""
import copy
import numpy as np
from replay227 import OUT, ROOT, forced
from causes227 import regions, load
from scripts.earth_event_atlas import save
from planet_tectonics.mantle_flow import Z_660_M, synthesis


def field(flow, record):
    loads = record.layer_loads(flow.z_cut,len(flow.radii),flow.g.radius,flow.lmax,
                               flow.nthreads,flow.factor)
    return flow.kernels.surface(loads)[0]/flow.rho_m


def advance(sim, mask):
    flow = sim.mantle.flow
    r = copy.deepcopy(flow.record)
    r._take(mask)
    initial = r.total_mass()
    gone = r.exited_kg
    result = {}
    for age in range(41,14,-1):
        r.advance(1,sim.g.radius,arrival=-age)
        r.merge(sim.g,flow.z_cut)
        np.testing.assert_allclose(r.total_mass() + (r.exited_kg-gone),initial,rtol=1e-10)
        if age in (40,35,30,25,20,15):
            result[age] = field(flow,r)
    return result


def main():
    sim,_ = forced.resume(ROOT,42,OUT)
    a,x = load()
    flow = sim.mantle.flow
    assert flow.target_power is None and sim.p['dt_myr']==1
    z = flow.record.z
    H = {}
    for key,mask in [('inherited',z>=0),('deep',z>=Z_660_M),('upper',(z<Z_660_M)&(z>=flow.z_cut)),
                     ('shallow',z<flow.z_cut)]:
        H[key] = advance(sim,mask)
    rows = []
    for name,m in regions(a).items():
        def at(t):
            loc = sim.g.xyz[x['nodes'][t,m]]
            def mean(v):
                return np.average(v,weights=a['area'][m])
            return dict(actual=mean(x['air'][t,m]),
                        **{k:mean(synthesis(v[t],flow.lmax,loc)) for k,v in H.items()})
        beg,end = (40,25) if name in ('Amazon','Parana') else (30,15)
        for old,young in [(beg,end)]+[(t,t-5) for t in range(beg,end,-5)]:
            u,v = at(old),at(young)
            delta = {k:v[k]-u[k] for k in u}
            rows.append(dict(region=name,older=old,younger=young,**delta,
                        later=delta['actual']-delta['inherited'],
                        merge_residual=delta['inherited']-sum(delta[k] for k in ('deep','upper','shallow'))))
    save(OUT/'inheritance.csv',rows)
    print('Depth cut (km)',flow.z_cut/1000,'sink (mm/yr)',flow.record.v_lm*1000)
    for r in rows[::4]:
        print(r)


if __name__=='__main__':
    main()
