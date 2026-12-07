"""Pass 158 (journal 218), a check after the rule: the spread (area sd) of the dynamic field and of height on the
crust-defined interior (35-45 km crystalline), model parts against Holdt 1-30 / its l 4-30; and the field's
correlation with height there.  python dyn_spread.py <arm dir>"""
import sys, glob
sys.path[:0] = glob.glob('packages/*/src') + ['outputs/planet-calibration/precheck-p82-stepback',
                                              'outputs/planet-calibration/precheck-p101-degree']
import numpy as np
import common as C
from planet_landscape import graph_landscape as gl
from planet_tectonics import mantle_flow as mf
from degree_split import holdt
ARM = sys.argv[1]; g = C.graph(); a = g.area


def sd(x, m):
    w = a[m]; mu = (w*x[m]).sum()/w.sum(); return float(np.sqrt((w*(x[m]-mu)**2).sum()/w.sum()))


def cor(x, y, m):
    w = a[m]; x = x[m]-(w*x[m]).sum()/w.sum(); y = y[m]-(w*y[m]).sum()/w.sum()
    return float((w*x*y).sum()/np.sqrt((w*x*x).sum()*(w*y*y).sum()))


E = C.earth(C.run_params(f'{ARM}/seed1001'))
ice = E['ice']; h30 = holdt(g, 'degree_1_to_30.grd'); L = mf.alm_l(30)
h13 = mf.synthesis(np.where(L <= 3, mf.point_alm(g.xyz, h30*a/g.radius**2, 30), 0), 30, g.xyz)
ei = E['cont'] & ~ice & (gl.distance_to(~E['cont'] & ~ice, g.nbr, g.dist, 301e3) >= 300e3) & (E['Tc'] >= 35e3) & (E['Tc'] < 45e3)
print(f"Earth interior 35-45 km: sd height {sd(E['z'], ei):.0f}; Holdt 1-30 {sd(h30, ei):.0f}, l 4-30 {sd(h30-h13, ei):.0f}; "
      f"corr(Holdt, height) {cor(h30, E['z'], ei):+.2f}; corr(height - Holdt, Holdt) {cor(E['z']-h30, h30, ei):+.2f}")
for s in C.SEEDS:
    P = C.planet(s, 't+0000.0', ARM); q = np.load(f'{ARM}/seed{s}/snapshots/t+0000.0.npz')
    pl = mf.synthesis(q['flow_topography_alm_m'].astype(np.complex128), int(q['flow_lmax']), g.xyz)
    b = P['dyn_air']-pl; z = P['zd']-P['sea']; c = P['cont']
    m = c & (gl.distance_to(~c, g.nbr, g.dist, 301e3) >= 300e3) & (P['T'] >= 35e3) & (P['T'] < 45e3)
    print(f"seed {s} interior 35-45 km: sd height {sd(z, m):.0f}; field {sd(pl+b, m):.0f} (placed {sd(pl, m):.0f}, "
          f"blind {sd(b, m):.0f}); corr(field, height) {cor(pl+b, z, m):+.2f}; corr(height - field, field) "
          f"{cor(z-pl-b, pl+b, m):+.2f}")
