"""Short functional checks, no terrain or calibration decisions."""
import numpy as np
from planet_grid.sphere_graph import CubeSphere
from planet_tectonics.plates import PlateSim


def main():
    g = CubeSphere(24)
    for interface in ('open','partial'):
        for seed in range(1001,1007):
            s = PlateSim(g,seed=seed,params=dict(threads=1,erosion=False,flow_power='flow',
                         flow_lmax=31,mantle_interface=interface,slab_transport='stokes'))
            for _ in range(20):
                s.step()
            a = s.state()
            for field in ('flow_topography_alm_m','flow_velocity_alm_m_yr','dynamic_topography_air_m'):
                assert np.isfinite(a[field]).all() and np.abs(a[field]).max()>0.
            r = s.mantle.flow.record
            assert r.deposited_kg>0.
            np.testing.assert_allclose(r.total_mass()+r.exited_kg,r.deposited_kg,rtol=1.e-10)
            print(interface,seed,r.size,r.z.max(),flush=True)


if __name__=='__main__':
    main()
