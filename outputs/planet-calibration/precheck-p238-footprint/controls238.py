"""Free motion and two-plate geometry tests independent of the mapped Earth flux."""
import sys
from unittest.mock import patch
import numpy as np
from run238 import OUT,Monitor,ocean_area
import controls237
from planet_grid.fields import rotation
from planet_grid.sphere_graph import CubeSphere
from planet_tectonics.plate import Plate
from planet_tectonics.plates import PlateSim
from compare237 import save


def geometry():
    axis = np.array([1.,2.,3.])/np.sqrt(14.)
    pole = np.cross(axis,[1.,0.,0.])
    pole /= np.linalg.norm(pole)
    results = []
    for n in (48,96,192):
        g = CubeSphere(n)
        s = PlateSim.__new__(PlateSim)
        s.g = g
        s.world = {'cont':np.zeros(g.size,bool)}
        side = g.xyz@axis>=0
        s.plates = [Plate(i,g.size,axis,0.) for i in (0,1)]
        for p,mask in zip(s.plates,[side,~side]):
            p.mask = mask
        # Use a fixed angle at every resolution. Rigid transport,
        # tangential sliding and equal opening and closure hemispheres.
        angle = .06
        for mode in ('rigid','slide','open'):
            for p,sign in zip(s.plates,[1,-1]):
                p.Q = rotation(axis,sign*.23)
            ocean_area.measure(s)
            area = s.ocean_coverage
            np.testing.assert_allclose(area['world_m2'],area['exposed_m2']+area['missing_m2'],rtol=1.e-12)
            assert area['missing_m2']==0
            total = 0.
            for p,sign in zip(s.plates,[1,-1]):
                pt = g.xyz[p.mask]@p.Q.T
                a = pole if mode=='open' else axis
                p.Q = rotation(a,(1 if mode=='rigid' else sign)*angle)@p.Q
                q = g.xyz[p.mask]@p.Q.T
                # The other hemisphere is a continuous rotating cap.
                normal = rotation(a,(1 if mode=='rigid' else -sign)*angle)@axis
                crossed = sign*(q@normal)<-1.e-12  # boundary ties stay on the original side
                assert np.all(sign*(pt@axis)>=-1.e-12)
                if sign==1:
                    total = p.ocean_m2[p.mask][crossed].sum()
            expected = 4*g.radius**2*angle if mode=='open' else 0.
            if expected==0:
                assert total==0.
            results.append(dict(n=n,mode=mode,expected=expected/1e6,measured=total/1e6,
                                relative=total/expected-1 if expected else None))
    OUT.mkdir(exist_ok=True)
    save(OUT/'geometry.csv',results)


if __name__=='__main__':
    geometry()
    with patch.multiple(controls237,Monitor=Monitor,OUT=OUT):
        for seed in map(int,sys.argv[1:]):
            controls237.run(seed,'footprint')
