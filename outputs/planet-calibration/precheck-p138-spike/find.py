"""Pass 138: replay a sweep seed to a time, check it against the saved snapshot, then step on, printing the highest
node, its crust and its neighbours' after every step.
  python outputs/planet-calibration/precheck-p138-spike/find.py <seed dir> <check time> <end time>"""
import sys, glob, json, pickle
sys.path[:0] = glob.glob('packages/*/src')
import numpy as np
from pathlib import Path
from planet_grid.sphere_graph import CubeSphere
from planet_tectonics.plates import PlateSim
sd = Path(sys.argv[1]); tc, te = float(sys.argv[2]), float(sys.argv[3])
st = json.loads((sd/'stats.json').read_text())
params = {k: (int(v) if k == 'threads' else v) for k, v in st['params'].items()}
g = CubeSphere(st['n'])
sim = PlateSim(g, seed=int(sd.name[4:]), t0=-st['years'], params=params)
while sim.t < tc-1e-6:
    sim.step()
z = np.load(sd/'snapshots'/f't{tc:+07.1f}.npz')
s = sim.state()
for k in ('crust_thickness_m', 'continental', 'elevation_m'):
    same = np.array_equal(s[k], z[k])
    print('check', k, 'IDENTICAL' if same else f'DIFFERENT max {np.abs(s[k].astype(float)-z[k].astype(float)).max()}')
nb = np.where(g.nbr >= 0, g.nbr, np.arange(g.size)[:, None])
while sim.t < te-1e-6:
    sim.step()
    s = sim.state(); e = s['elevation_m']; T = s['crust_thickness_m']
    i = int(np.argmax(e))
    ex = T-T[nb].max(1)
    spikes = np.flatnonzero(s['continental'] & (ex > 20e3))
    print(f"t {sim.t:.0f}: max {e[i]:.0f} m at node {i} crust {T[i]/1e3:.1f} km owner {s['plate_id'][i]} lith age {s['lithosphere_age_myr'][i]:.1f}"
          f" | nbr crust {np.round(T[nb[i]]/1e3, 1).tolist()} | spikes {[(int(j), round(float(T[j])/1e3, 1)) for j in spikes]}", flush=True)
