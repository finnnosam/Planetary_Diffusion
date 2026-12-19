"""Short integration checks on development seeds and a full-resolution restart."""
from run261 import OUT,sys,CubeSphere,np,save
from plates260 import generated
from planet_tectonics.plates import PlateSim
from scripts import plate_checkpoint


def check(sim):
    state = sim.state()
    dep,held,out = state['slab_record_kg']
    z = state['elevation_m']
    # Check the committed double-precision solution and bound rounding in the float32 export.
    exact = sim._surface[1]
    np.testing.assert_array_equal(z,exact.astype(np.float32))
    water = np.maximum(-exact,0.)@sim.g.area/1.e9-sim.p['water_volume_km3']
    exported = np.maximum(-z,0.)@sim.g.area/1.e9-sim.p['water_volume_km3']
    assert abs(exported-water)<=abs(z-exact)@sim.g.area/1.e9+1.e-5
    f = sim.mantle.flow
    r = f.record
    assert abs(water)<1. and np.isfinite(z).all() and np.isfinite(f.V).all(), (sim.t,water,exported)
    assert abs(dep-held-out)<=max(1.,dep)*1.e-10
    return dict(t=sim.t,water=water,exported=exported,peak=z.max(),error=abs(dep-held-out)/max(1.,dep),
                active=int(r.released.sum()) if r.released is not None else 0,
                held=held,exit=out,velocity=np.linalg.norm(f.V))


def run(seed):
    seed = int(seed)
    if seed:
        p = dict(threads=2,slab_transport='stokes')
        if seed%2==0:
            p.update(claim_rule='local',flow_power='physical',mantle_interface='partial')
        sim = PlateSim(CubeSphere(49),seed=seed,params=p)
        steps = 50
    else:
        sim = generated(45)
        sim.p['slab_transport'] = sim.mantle.p['slab_transport'] = sim.mantle.flow.transport = 'stokes'
        steps = 3
    rows = []
    for i in range(steps):
        sim.step()
        rows.append(check(sim))
    assert rows[-1]['active']>0
    save(OUT/f'seed{seed}.csv',rows)
    print(seed,rows[-1],flush=True)
    if seed==1001:
        from tempfile import TemporaryDirectory
        from pathlib import Path
        with TemporaryDirectory(dir=OUT) as folder:
            path = Path(folder)/'test.npz'
            plate_checkpoint._write(sim,path,261)
            fork = PlateSim(sim.g,seed=seed,params=p)
            plate_checkpoint._read(path,49,seed,2,261,fork)
            for s in (sim,fork):
                s.step()
            for key in ('z','pos','mass','released'):
                np.testing.assert_array_equal(getattr(sim.mantle.flow.record,key),getattr(fork.mantle.flow.record,key))
            np.testing.assert_array_equal(sim.state()['elevation_m'],fork.state()['elevation_m'])


if __name__=='__main__':
    run(sys.argv[1])
