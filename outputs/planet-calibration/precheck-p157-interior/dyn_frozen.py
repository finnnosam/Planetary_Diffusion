"""Pass 157 (journal 217): the model's dynamic topography under far land at 0 Myr, frozen: the far-low share with the
surface as saved, with dyn removed at the saved sea level, and with dyn removed and the sea re-levelled to hold the
ocean's volume (flat-water approximation: the sea moves by the mean dyn change under water over the water's area).
Also dyn's area means over land, far land and water.  python dyn_frozen.py <arm dir>"""
import sys, glob
sys.path[:0] = glob.glob('packages/*/src') + ['outputs/planet-calibration/precheck-p82-stepback']
import numpy as np
import common as C
from planet_landscape import graph_landscape as gl

ARM = sys.argv[1]
g = C.graph(); a = g.area
nb = np.where(g.nbr >= 0, g.nbr, np.arange(g.size)[:, None])


def far_low(z):
    land = z > 0
    d = gl.distance_to(~land & land[nb].any(1), g.nbr, g.dist, 301e3)
    far = land & (d >= 300e3)
    return 100*a[far & (z < 200)].sum()/a[far].sum(), a[far].sum()/1e12


for s in C.SEEDS:
    P = C.planet(s, 't+0000.0', ARM)
    z = P['zd']-P['sea']; dyn = P['dyn']
    wet = z < 0
    land = ~wet
    d = gl.distance_to(wet & land[nb].any(1), g.nbr, g.dist, 301e3)
    far = land & (d >= 300e3)
    m = lambda x, k: float((a[k]*x[k]).sum()/a[k].sum())
    f0, A0 = far_low(z)
    f1, _ = far_low(z-dyn)
    shift = m(dyn, wet)                    # removing dyn raises the floor by -dyn: the sea rises by that mean (flat water)
    f2, _ = far_low(z-dyn+shift)
    print(f"seed {s}: dyn mean land {m(dyn, land):+.0f} far {m(dyn, far):+.0f} water {m(dyn, wet):+.0f} m | far-low "
          f"{f0:.1f}% -> dyn removed {f1:.1f}% -> and sea re-levelled ({-shift:+.0f} m) {f2:.1f}%")
