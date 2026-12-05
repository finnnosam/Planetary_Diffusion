"""Pass 141 prototype: the coverage sum rule (new crust where total coverage <= 1/2, contested where >= 3/2) with each
plate's mask indicator smoothed in its own frame (it passes of the 3 x 3 node mean) before the nine-point sampling.
Static positions of two complementary hemispheres after k steps of 3 cm/yr a side: shear (expect no gap, no contest)
and opening (expect a gap of 2 R^2 x the relative angle, the lune).
  python outputs/planet-calibration/precheck-p140-transform/coverage_proto.py"""
import sys, glob
sys.path[:0] = glob.glob('packages/*/src')
import numpy as np
from planet_grid import fields
from planet_grid.sphere_graph import CubeSphere
g = CubeSphere(217); a = g.area; R = g.radius
nb = np.where(g.nbr >= 0, g.nbr, np.arange(g.size)[:, None])
sub = np.concatenate([g.xyz[:, None, :], g.xyz[:, None, :]+(g.xyz[nb]-g.xyz[:, None, :])/3.], 1)
sub /= np.linalg.norm(sub, axis=2, keepdims=True)
w9 = np.concatenate([a[:, None], a[nb]], 1)


def smooth(f, it):
    for _ in range(it):
        f = (np.concatenate([f[:, None], f[nb]], 1)*w9).sum(1)/w9.sum(1)
    return f


def cover(f, Q):
    return f[fields.nearest_nodes(g, sub.reshape(-1, 3)@Q)].reshape(g.size, 9).mean(1)


th = 3e-2*1e6/R
for raw in ((1, 2, 3), (2, -3, 1), (-3, 1, 4)):
    axis = np.array(raw, float)/np.linalg.norm(raw)
    e = np.cross(axis, [1., 0., 0.] if abs(axis[0]) < .9 else [0., 1., 0.]); e /= np.linalg.norm(e)
    side = g.xyz@axis >= 0
    for it in (0, 1, 2, 3):
        fA, fB = smooth(side.astype(float), it), smooth((~side).astype(float), it)
        out = []
        for k in (1, 3, 10):
            for motion, ax in (('shear', axis), ('open', e)):
                S = cover(fA, fields.rotation(ax, k*th)) + cover(fB, fields.rotation(ax, -k*th))
                gap = a[S <= .5].sum()/1e6; con = a[S >= 1.5].sum()/1e6
                exp = 2*R**2*2*k*th/1e6 if motion == 'open' else 0.
                out.append(f"{motion}{k} gap {gap:6.0f}" + (f" ({gap/exp*100:3.0f}%)" if exp else "") + f" con {con:6.0f}")
        print(f"{str(raw):10s} smooth {it}: " + ' | '.join(out), flush=True)
