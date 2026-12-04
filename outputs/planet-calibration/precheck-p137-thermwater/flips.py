"""Pass 137, P6 (journal 194; pass 136's decomp.py with thermal_water_rule as a fifth argument, each rule on its
own trajectory). Pass 136, R3 follow-up (diagnostic): which branch of the surface solve makes a small change of the load level flip
land and water? Grid 217, seed 9999, 60 steps (lag.py's state). Shifts the stored load level by +-1 m on the frozen
state and reads surface() (pure): flipped area per m, for the default and with each sea-level switch held off in turn:
the lithosphere's thermal term (water-loaded where z + dl + dyn < s0: the whole term x rho_m/(rho_m-rho_w)), the
oceanic 'above' switch, the continental-sediment dry/wet switch.
  python outputs/planet-calibration/precheck-p136-sealevel/flips.py 217 9999 60 out.json below"""
import sys, json, glob
sys.path[:0] = glob.glob('packages/*/src')
import numpy as np
from planet_grid.sphere_graph import CubeSphere
from planet_tectonics.plates import PlateSim
from planet_tectonics.lithosphere import elevation_term
n, seed, K = map(int, sys.argv[1:4])
rule = sys.argv[5] if len(sys.argv) > 5 else "whole"
out = sys.argv[4]
g = CubeSphere(n)
a = g.area
sim = PlateSim(g, seed=seed, t0=-250., params={'threads': 2, 'thermal_water_rule': rule})
for _ in range(K):
    sim.step()
s = sim.sea_level
p = sim.p


def flips(delta):
    sim.sea_level = s
    z0, _, l0 = sim.surface()
    sim.sea_level = s+delta
    z1, _, l1 = sim.surface()
    sim.sea_level = s
    f = (z0 > 0) != (z1 > 0)
    return f, z1-z0, l1-l0


res = {"t": sim.t, "sea_level_m": s, "rule": rule}
for delta in (1., -1.):
    f, dz, dl_ = flips(delta)
    cont = sim.world['cont']
    dl = np.where(cont, elevation_term(sim.t-sim.world['therm'], p), 0.)
    big = np.abs(dz) > 50.
    res[f'shift_{delta:+.0f}'] = {
        'flip_km2': float(a[f].sum()/1e6), 'flip_cont_km2': float(a[f & cont].sum()/1e6),
        'dlevel_m': dl_, 'nodes_dz_gt_50m_km2': float(a[big].sum()/1e6),
        'big_cont_share': float(a[big & cont].sum()/max(a[big].sum(), 1.)),
        'big_median_abs_dz_m': float(np.median(np.abs(dz[big]))) if big.any() else 0.,
        'big_median_thermal_term_m': float(np.median(dl[big])) if big.any() else 0.,
        'big_median_ratio_dz_over_0.45dl': float(np.median(np.abs(dz[big])/np.maximum(np.abs(dl[big])*(p['rho_water']/(p['rho_mantle']-p['rho_water'])), 1e-9))) if big.any() else 0.,
        'flip_median_abs_dz_m': float(np.median(np.abs(dz[f]))) if f.any() else 0.}
    print(delta, res[f'shift_{delta:+.0f}'], flush=True)
# the thermal term off: the switch and the term go together; flips per m without it
sim.p = {**p, 'lithosphere': 'none'}
f, dz, _ = flips(1.)
res['lithosphere_none_shift_+1'] = {'flip_km2': float(a[f].sum()/1e6), 'nodes_dz_gt_50m_km2': float(a[np.abs(dz) > 50.].sum()/1e6)}
print('lithosphere none', res['lithosphere_none_shift_+1'], flush=True)
json.dump(res, open(out, 'w'), indent=1)
