"""Separate slab loading, lateral transport, and entry into the flow calculation."""
import numpy as np
from record224 import ROOT, OUT, RUN, forced, win, OLD


def run():
    sim, hosts = forced.resume(ROOT,85,RUN)
    sim.network_rule = forced.DEFAULT_NETWORK_RULE
    flow = sim.mantle.flow
    r = flow.record
    path = OUT/'slabs'
    path.mkdir(exist_ok=True)
    for t in range(85,-1,-1):
        if t < 85:
            hosts, _ = forced.drive(sim,hosts,ROOT/'stages',t+1)
        win.water(sim)
        with np.load(OLD/f'persist/{t:03}.npz') as f:
            np.testing.assert_array_equal(win.keys(sim),f['live'].cumsum())
        keep = r.z>=flow.z_cut
        # Sub-cut parcels make zero contribution. Birth is mass averaged on deep mergers.
        np.savez_compressed(path/f'{t:03}.npz',pos=r.pos[keep],mass=r.mass[keep],z=r.z[keep],
                            born=r.born[keep],H=flow.H)
        if t%10==0:
            print(t,keep.sum(),flush=True)


if __name__ == '__main__':
    run()
