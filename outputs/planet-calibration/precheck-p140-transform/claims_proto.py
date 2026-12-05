"""Pass 141 prototype: one-step claims of two complementary hemispheres (the review's static test) under several claim
rules. Gap and overlap areas, km2, for shear and co-rotation at 3 cm/yr a side, and opening (gap against analytic).
  python outputs/planet-calibration/precheck-p140-transform/claims_proto.py"""
import sys, glob
sys.path[:0] = glob.glob('packages/*/src')
import numpy as np
from planet_grid import fields
from planet_grid.sphere_graph import CubeSphere
g = CubeSphere(217); a = g.area; R = g.radius
nb = np.where(g.nbr >= 0, g.nbr, np.arange(g.size)[:, None])
sub = np.concatenate([g.xyz[:, None, :], g.xyz[:, None, :]+(g.xyz[nb]-g.xyz[:, None, :])/3.], 1)
sub /= np.linalg.norm(sub, axis=2, keepdims=True)


def smooth(f, it):
    for _ in range(it):
        f = (f[:, None]*0+np.concatenate([f[:, None], f[nb]], 1)).mean(1)
    return f


def frac(mask_f, Q, how):
    if how == 'nearest':
        return mask_f[fields.nearest_nodes(g, g.xyz@Q)]
    q = sub.reshape(-1, 3)@Q
    return mask_f[fields.nearest_nodes(g, q)].reshape(g.size, 9).mean(1)


th = 3e-2*1e6/R
for raw in ((0, 0, 1), (1, 2, 3), (2, -3, 1)):
    axis = np.array(raw, float)/np.linalg.norm(raw)
    e = np.cross(axis, [1., 0., 0.] if abs(axis[0]) < .9 else [0., 1., 0.]); e /= np.linalg.norm(e)
    side = g.xyz@axis >= 0
    masks = (side, ~side)
    for rule, it, how in (('nearest', 0, 'nearest'), ('9-point', 0, '9'), ('smooth1 nearest', 1, 'nearest'),
                          ('smooth1 9-point', 1, '9'), ('smooth2 9-point', 2, '9'), ('smooth3 9-point', 3, '9')):
        fs = [smooth(m.astype(float), it) for m in masks]
        out = []
        for motion, rots in (('shear', (fields.rotation(axis, th), fields.rotation(axis, -th))),
                             ('co-rot', (fields.rotation(axis, th),)*2),
                             ('open', (fields.rotation(e, th), fields.rotation(e, -th)))):
            c = np.stack([frac(f, Q, how) >= .5 for f, Q in zip(fs, rots)])
            n = c.sum(0)
            out.append(f"{motion} gap {a[n == 0].sum()/1e6:7.0f} over {a[n == 2].sum()/1e6:7.0f}")
        print(f"{str(raw):10s} {rule:16s} " + ' | '.join(out) + f" | analytic open {2*R**2*2*th/1e6:.0f}", flush=True)
