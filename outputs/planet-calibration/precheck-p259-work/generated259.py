"""Mechanical work using the moving plates and the slab record of seed 1001."""
from pathlib import Path
import numpy as np
from outer259 import setup
from audit259 import OUT,save,project,evaluate,budget,R,D
from scripts import plate_checkpoint


def main():
    setup()
    rows = []
    for age in (45,44):
        folder = Path(__file__).resolve().parents[1]/'precheck-p243-local'
        s = plate_checkpoint.restore(folder/f'before-{age}.npz',217,1001,2)
        assert s.t==-age
        g = s.g
        f = s.mantle.flow
        assert f.lmax==31 and s.p['mantle_interface']=='open'
        load = f.record.layer_loads(f.z_cut,len(f.radii),R,31,f.nthreads,f.factor)
        h,v = f.kernels.surface(load)
        np.testing.assert_allclose(v*31557600.,f.V,atol=1.e-12)
        omega = np.full((max(pl.id for pl in s.plates)+1,3),np.nan)
        for pl in s.plates:
            omega[pl.id] = pl.omega(R)
        assert s.owner.min()>=0 and np.isfinite(omega[s.owner]).all()
        vel = project(g,np.cross(omega[s.owner],g.xyz)*R)/31557600.
        for profile in ('sh08','continuation'):
            for mode,u in [('free',None),('plates',vel[None])]:
                y,w = evaluate(f.radii,load[None],np.zeros((1,len(D))),'open',u,profile)
                if profile=='sh08' and u is None:
                    assert np.linalg.norm(y[0,1]-h/3300)<1.e-4*np.linalg.norm(y[0,1])
                row = dict(age=age,profile=profile,forcing=mode,**budget(w,0,1,24))
                rows.append(row)
                print(row,flush=True)
        assert rows[-1]['lid']<rows[-3]['lid']
    save(OUT/'generated.csv',rows)


if __name__=='__main__':
    main()
