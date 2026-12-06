"""Pass 155: replay a sweep seed to a saved time (checked against its snapshot), then step on, printing one node's
column, owner and lithosphere age and the highest node after every step (journal 214).
  python trace.py <seed dir> <check time> <end time> <node> [key=value: set after the check, for the steps traced]"""
import sys, glob, json
sys.path[:0] = glob.glob('packages/*/src')
import numpy as np
from pathlib import Path
from planet_grid.sphere_graph import CubeSphere
from planet_tectonics.sim import PlateSim
sd = Path(sys.argv[1]); tc, te, i = float(sys.argv[2]), float(sys.argv[3]), int(sys.argv[4])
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
    print('check', k, 'IDENTICAL' if same else f'DIFFERENT max {np.abs(s[k].astype(float)-z[k].astype(float)).max()}', flush=True)
nb = np.r_[i, g.nbr[i][g.nbr[i] >= 0]]
for kv in sys.argv[5:]:
    k, v = kv.split('=')
    print('from here on', k, sim.p[k], '->', v, flush=True)
    sim.p[k] = v


def show(s):
    e = s['elevation_m']; T = s['crust_thickness_m']; p = s['plate_id']
    j = int(np.argmax(e))
    print(f"t {sim.t:.0f}: node {i} elev {e[i]:.0f} crust {T[i]/1e3:.1f} km sed {s['sediment_m'][i]:.0f} plate {p[i]} "
          f"lith {s['lithosphere_age_myr'][i]:.1f} boundary {s['boundary_type'][i]} conv {s['convergence_mm_yr'][i]:.1f} "
          f"tect {s['tectonic_thickening_m'][i]:.0f} | nbhd crust {np.round(T[nb]/1e3, 1).tolist()} plates {p[nb].tolist()} "
          f"| plates {len(np.unique(p))}, sizes of 40/41: {(p == 40).sum()}/{(p == 41).sum()} | max {e[j]:.0f} m at {j}", flush=True)


show(s)
while sim.t < te-1e-6:
    sim.step()
    show(sim.state())
