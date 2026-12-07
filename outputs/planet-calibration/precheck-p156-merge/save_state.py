"""Pass 156: replay a sweep seed to a saved time, check it against its snapshot, and pickle the simulation there
(journal 215).  python save_state.py <seed dir> <time> <out.pkl>"""
import sys, glob, json, pickle
sys.path[:0] = glob.glob('packages/*/src')
import numpy as np
from pathlib import Path
from planet_grid.sphere_graph import CubeSphere
from planet_tectonics.sim import PlateSim
sd = Path(sys.argv[1]); tc = float(sys.argv[2])
st = json.loads((sd/'stats.json').read_text())
params = {k: (int(v) if k == 'threads' else v) for k, v in st['params'].items()}
g = CubeSphere(st['n'])
sim = PlateSim(g, seed=int(sd.name[4:]), t0=-st['years'], params=params)
while sim.t < tc-1e-6:
    sim.step()
z = np.load(sd/'snapshots'/f't{tc:+07.1f}.npz')
s = sim.state()
for k in ('crust_thickness_m', 'continental', 'elevation_m'):
    print('check', k, 'IDENTICAL' if np.array_equal(s[k], z[k]) else 'DIFFERENT', flush=True)
flex = [o for o in vars(sim).values() if hasattr(o, 'sht')]
for o in flex:                                   # ducc0's module is not picklable; load_state puts it back
    o.sht = None
with open(sys.argv[3], 'wb') as f:
    pickle.dump(sim, f, protocol=pickle.HIGHEST_PROTOCOL)
print('saved', sys.argv[3])

