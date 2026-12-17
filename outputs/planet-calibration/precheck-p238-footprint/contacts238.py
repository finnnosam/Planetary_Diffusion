"""One-step diagnostic including the real sampled contact and consumption decisions."""
import numpy as np
from controls238 import CubeSphere, PlateSim, Plate, OUT, save, rotation, ocean_area


def main():
    axis = np.array([1.,2.,3.])/np.sqrt(14.)
    pole = np.cross(axis,[1.,0.,0.])
    pole /= np.linalg.norm(pole)
    angle = .06
    rows,delayed = [],[]
    for n in (48,96,192):
        g = CubeSphere(n)
        side = g.xyz@axis >= 0
        s = PlateSim(g,seed=1001,params=dict(threads=2,mantle=False,claim_rule='footprint'))
        delay = s.p['hidden_steps']
        for mode,steps in [('rigid',1),('slide',1),('open',1),('rigid',8),('slide',8)]:
            s.p['hidden_steps'] = 0 if steps==1 else delay
            s.plates = []
            s.consumed_pending = None
            s.polarity = {}
            s._forward_cache = {}
            for k,sign in enumerate((1,-1)):
                a = pole if mode=='open' else axis
                p = Plate(k,g.size,a if mode=='rigid' else a*sign,angle*g.radius/1e4)
                p.Q = rotation(axis,.23 if steps>1 else sign*.23)
                p.mask = side.copy() if k==0 else ~side
                p.thick[:] = s.p['ocean_thick_m']
                p.born[:] = -350.
                s.plates.append(p)
            s.compose_from_plates()
            opening = 0.
            for _ in range(steps):
                s._forward_cache = {}
                ocean_area.measure(s)
                for p in s.plates:
                    p.Q = rotation(p.axis,angle)@p.Q
                idx,claims = s._claims()
                s._world_from(idx,claims)
                z = np.zeros(g.size)
                s._update_rasters(z,idx,z.copy(),z.copy())
                opening += g.area[s.new_crust].sum()
            expected = 4*g.radius**2*angle if mode=='open' else 0.
            table = rows if steps==1 else delayed
            table.append(dict(n=n,mode=mode,steps=steps,exact_km2=expected/1e6,opening_km2=opening/1e6,
                              removed_km2=s.consumed_pending.sum()/1e6))
    save(OUT/'contacts.csv',rows)
    save(OUT/'delayed.csv',delayed)


if __name__=='__main__':
    main()
