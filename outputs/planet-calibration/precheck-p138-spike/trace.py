"""Pass 138: replay a sweep seed to the step before a spike, then trace that step stage by stage at one node: the
world's crust, continental flag and owner after each stage, the stage's own increments where it hands them over, and
every plate's raster value at the node's plate-frame position before and after. The trace only reads.
  python outputs/planet-calibration/precheck-p138-spike/trace.py <seed dir> <time before the step> <node>"""
import sys, glob, json
sys.path[:0] = glob.glob('packages/*/src')
import numpy as np
from pathlib import Path
from planet_grid import fields
from planet_grid.sphere_graph import CubeSphere
from planet_tectonics.plates import PlateSim
from planet_tectonics import crust_flow
sd = Path(sys.argv[1]); t1 = float(sys.argv[2]); i = int(sys.argv[3])
st = json.loads((sd/'stats.json').read_text())
params = {k: (int(v) if k == 'threads' else v) for k, v in st['params'].items()}
g = CubeSphere(st['n'])
sim = PlateSim(g, seed=int(sd.name[4:]), t0=-st['years'], params=params)
while sim.t < t1-1e-6:
    sim.step()
nb = g.nbr[i][g.nbr[i] >= 0]
w = lambda: sim.world


def show(tag, extra=''):
    W = sim.world
    print(f"{tag:28s} thick {W['thick'][i]/1e3:7.2f} km cont {bool(W['cont'][i])} owner {int(sim.owner[i]) if hasattr(sim, 'owner') else -1}"
          f" | nbr thick {np.round(W['thick'][nb]/1e3, 1).tolist()} {extra}", flush=True)


def plates_at(tag):
    out = []
    for pl in sim.plates:
        j = fields.nearest_nodes(g, (pl.Q.T@g.xyz[i])[None])[0]
        if pl.mask[j]:
            out.append((pl.id, round(float(pl.thick[j])/1e3, 2), bool(pl.cont[j])))
    print(f"{tag:28s} plates holding the point: {out}", flush=True)


show('before step'); plates_at('before step')
orig = {}
for name in ('_claims', '_world_from', '_rift', '_subduction_thickening', '_erode', '_sediment_basins_to_continent',
             '_update_rasters', '_backarc_strips', '_separate_pieces', '_classify', '_update_motion', '_merge_events',
             '_split_events', 'commit_surface'):
    f = getattr(sim, name)

    def wrap(*a, _f=f, _n=name, **k):
        info = ''
        if _n == '_erode':
            info = f"(thick handed to erosion {a[0][i]/1e3:.2f} km)"
        if _n == '_update_rasters':
            info = f"(dthick {a[0][i]/1e3:+.2f} km)"
        r = _f(*a, **k)
        if _n == '_rift':
            info = f"(rift dthick {r[i]/1e3:+.2f} km)"
        if _n == '_subduction_thickening':
            info = f"(sub {r[i]/1e3:+.2f} km; nbr {np.round(r[nb]/1e3, 2).tolist()})"
        if _n == '_erode':
            info += f" (erosion dthick {r[0][i]/1e3:+.2f} km)"
        show('after '+_n, info)
        if _n in ('_world_from', '_update_rasters', '_separate_pieces', '_merge_events', '_split_events'):
            plates_at('after '+_n)
        return r
    setattr(sim, name, wrap)
flow = crust_flow.flow


def flow_w(s, th, dt):
    r = flow(s, th, dt)
    print(f"{'crust_flow':28s} th {th[i]/1e3:.2f} -> {r[i]/1e3:.2f} km", flush=True)
    return r
crust_flow.flow = flow_w
sim.step()
print('events this step:', [e for e in sim.events if abs(e['t']-sim.t) < 1e-6])
