"""Replay actual positive trench sources from short development runs."""
from volume270 import run, np, OUT, save, DIP
from planet_grid.sphere_graph import CubeSphere
from planet_tectonics.motion import BOUNDARY_NODE_H
from planet_tectonics.plates import PlateSim


def capture(g,seed,years):
    s = PlateSim(g,seed=seed,params=dict(threads=1,erosion=False,flow_power='flow',
                   flow_lmax=31,mantle_interface='open',slab_transport='stokes'))
    np.testing.assert_allclose(np.radians(s.p['slab_dip_deg']),DIP)
    end = s.t+years
    subduct = s.mantle.subduct
    records = []
    def record(t,dt,xyz,dirn,mass,speed):
        keep = mass>0.
        area = speed*dt*1.e6*BOUNDARY_NODE_H*np.sqrt(g.area.mean())
        records.append(dict(pos=xyz[keep],direction=dirn[keep],mass=mass[keep],area=area[keep],
                            speed=speed[keep],burial=np.full(keep.sum(),end-t)))
        subduct(t,dt,xyz,dirn,mass,speed)
    s.mantle.subduct = record
    for _ in range(years):
        s.step()
    a = s.state()
    for k in ('flow_topography_alm_m','flow_velocity_alm_m_yr','dynamic_topography_air_m'):
        assert np.isfinite(a[k]).all()
    r = s.mantle.flow.record
    d = {k:np.concatenate([v[k] for v in records]) for k in records[0]}
    np.testing.assert_allclose([r.total_mass()+r.exited_kg,d['mass'].sum()],r.deposited_kg,rtol=1.e-10)
    return d


def main():
    g = CubeSphere(24)
    rows = []
    for seed in range(1001,1007):
        d = capture(g,seed,30)
        log = run(str(seed),'exchange',events=d,years=30)
        rows.append(dict(seed=seed,count=len(d['mass']),released=log[-1]['vol'],
                         peak=max(r['peak'] for r in log),error=max(r['error'] for r in log)))
        print(rows[-1],flush=True)
    save(OUT/'generated.csv',rows)


if __name__=='__main__':
    main()
