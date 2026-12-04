"""Pass 138: the docked arc crust's largest single-node gain in every step of a whole run, replayed from a sweep seed
with the docking spread wrapped (the trajectory is unchanged; the replay is checked against the saved 0 Myr snapshot).
Prints per step the largest gain, its node and the number of nodes gaining more than 10 and 20 km; then a summary.
  python outputs/planet-calibration/precheck-p138-spike/dockgain.py <seed dir> > out.txt"""
import sys, glob, json
sys.path[:0] = glob.glob('packages/*/src')
import numpy as np
from pathlib import Path
from planet_grid.sphere_graph import CubeSphere
from planet_tectonics.plates import PlateSim
import planet_tectonics.crust as crust
rec = []
def wrap(f):
    def w(*a, **k):
        out = f(*a, **k)
        rec.append(out.copy())
        return out
    return w
crust.spread_to_band = wrap(crust.spread_to_band)
crust.spread_to_band_owner = wrap(crust.spread_to_band_owner)
sd = Path(sys.argv[1])
st = json.loads((sd/'stats.json').read_text())
params = {k: (int(v) if k == 'threads' else v) for k, v in st['params'].items()}
g = CubeSphere(st['n'])
sim = PlateSim(g, seed=int(sd.name[4:]), t0=-st['years'], params=params)
rows = []
while sim.t < -1e-6:
    rec.clear()
    sim.step()
    gain = np.sum(rec, axis=0) if rec else np.zeros(g.size)
    i = int(np.argmax(gain))
    rows.append((sim.t, gain[i], int((gain > 10e3).sum()), int((gain > 20e3).sum())))
    print(f"t {sim.t:.0f}: max gain {gain[i]/1e3:.1f} km at {i}; nodes > 10 km {rows[-1][2]}, > 20 km {rows[-1][3]}", flush=True)
z = np.load(sd/'snapshots'/'t+0000.0.npz'); s = sim.state()
print('replay check at 0 Myr:', 'IDENTICAL' if all(np.array_equal(s[k], z[k]) for k in ('crust_thickness_m', 'continental', 'elevation_m')) else 'DIFFERENT')
G = np.array([r[1] for r in rows])/1e3
print(f"summary {params.get('dock_spread')}: steps {len(G)}; max gain p50/p90/p99/max {np.percentile(G,50):.1f}/{np.percentile(G,90):.1f}/"
      f"{np.percentile(G,99):.1f}/{G.max():.1f} km; steps with a node > 20 km {sum(r[3] > 0 for r in rows)}, node-steps > 20 km "
      f"{sum(r[3] for r in rows)}, > 10 km {sum(r[2] for r in rows)}")
