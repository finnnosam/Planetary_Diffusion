"""Attribution only. Compare the exact replay with delaying just the preceding weld."""
from unittest.mock import patch

import numpy as np
from planet_grid.fields import nearest_nodes, rotation
from planet_tectonics.plates import PlateSim
from peak243 import HERE, plate_checkpoint

WORLD = 12569


def run(delay=False):
    s = plate_checkpoint.restore(HERE/'before-45.npz', 217, 1001, 2)
    g = s.g
    merge = PlateSim.merge
    compose = PlateSim._world_from
    before = {}

    def weld(sim, big, small):
        if s.t == -44 and small.id == 35:
            if delay:
                return
            before.update({k: getattr(big, k).copy() for k in ('mask', 'thick', 'sed')})
            merge(sim, big, small)
            rot = rotation(big.axis, big.speed*1.e4/g.radius)
            j = nearest_nodes(g, g.xyz[[WORLD]]@rot@big.Q)[0]
            for site in [j, *g.nbr[j]]:
                if site < 0:
                    continue
                print('weld', site, before['mask'][site], before['thick'][site], big.thick[site],
                      before['sed'][site], big.sed[site])
        else:
            merge(sim, big, small)

    def composed(sim, *args, **kwargs):
        compose(sim, *args, **kwargs)
        if s.t == -43:
            print('composed', s.owner[WORLD], s._claim_idx[s.owner_slot[WORLD], WORLD],
                  s.world['thick'][WORLD], s.world['sed'][WORLD])

    with patch.object(PlateSim, 'merge', weld), patch.object(PlateSim, '_world_from', composed):
        for _ in range(2):
            s.step()
            state = s.state()
            z = state['elevation_m']
            print('delayed', delay, s.t, z.max(), z[WORLD], state['dynamic_topography_m'][WORLD])
    if not delay:
        assert z.argmax() == WORLD and z.max() == np.float32(10553.888671875)


if __name__ == '__main__':
    run()
    run(True)
