r"""Pass 135, beside A (reported, not deciding): on the interior class (crust 30-45 km, > 300 km from crust >= 45 km,
land), control against arm at 0 Myr, six-seed means of area-weighted medians: crystalline crust, sediment, height on
the datum, the sea on the datum, the lithosphere term and the dynamic topography."""
import sys
import numpy as np
sys.path.insert(0, 'outputs/planet-calibration/precheck-p135-p4')
sys.path.insert(0, 'outputs/planet-calibration/precheck-p82-stepback')
import where_height as W                                         # noqa: E402
import common as C                                               # noqa: E402
from planet_landscape import graph_landscape as gl               # noqa: E402

g = C.graph(); a = g.area
keys = ('T_km', 'sed_m', 'zd', 'sea', 'cterm', 'dyn', 'local_minus_cterm', 'rest')
out = {arm: {k: [] for k in keys} for arm in W.ARMS}
for s in W.SEEDS:
    for arm in W.ARMS:
        P = C.planet(s, 't+0000.0', f'{W.SWEEP}/{arm}')
        z = P['zd']-P['sea']; T = P['T']; belt = T >= 45e3
        near = gl.distance_to(belt, g.nbr, g.dist, cutoff=4e5) <= 3e5
        m = (z > 0) & ~belt & ~near & (T >= 30e3)
        w = a[m]; q = lambda x: float(C.wq(x[m], w, .5))
        o = out[arm]
        o['T_km'].append(q(T)/1e3); o['sed_m'].append(q(P['sh'])); o['zd'].append(q(P['zd'])); o['sea'].append(P['sea'])
        o['cterm'].append(q(P['cterm'])); o['dyn'].append(q(P['dyn']))
        o['local_minus_cterm'].append(q(P['local']-P['cterm']-P['dyn'])); o['rest'].append(q(P['rest']))
for k in keys:
    c, r = np.array(out[W.ARMS[0]][k]), np.array(out[W.ARMS[1]][k])
    print(f'{k:18s} control {c.mean():9.1f}  arm {r.mean():9.1f}  paired {np.mean(r-c):+8.1f} (by seed ' +
          ' '.join(f'{x:+.0f}' for x in r-c) + ')')
