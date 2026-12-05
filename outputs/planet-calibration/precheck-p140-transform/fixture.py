"""Pass 140 (journal 197): two complementary hemispheres on the model's own composition path (rotate, _claims,
_world_from with the default 'overlap' read, _update_rasters with zero increments), under co-rotation, pure shear
(about the boundary's pole) and opening (about a pole on the boundary). Per step: created area (world nodes no plate
claims: new crust), consumed area (plate raster nodes removed), and at the end the area of crust younger than the
fixture. Ocean only, 7 km, formed 100 Myr before the start.
  python outputs/planet-calibration/precheck-p140-transform/fixture.py [n] [steps] [speeds cm/yr, comma list]
The environment variable CLAIM_RULE sets PARAMS claim_rule (pass 141; default 'nearest')."""
import sys, glob, json, os
sys.path[:0] = glob.glob('packages/*/src')
import numpy as np
from pathlib import Path
from planet_grid import fields
from planet_grid.sphere_graph import CubeSphere
from planet_tectonics.plate import Plate
from planet_tectonics.sim import PlateSim

n = int(sys.argv[1]) if len(sys.argv) > 1 else 217
steps = int(sys.argv[2]) if len(sys.argv) > 2 else 10
speeds = [float(v) for v in sys.argv[3].split(',')] if len(sys.argv) > 3 else [1., 3., 5.]
AXES = ((0, 0, 1), (1, 2, 3), (2, -3, 1), (-3, 1, 4))
g = CubeSphere(n)
a = g.area
R = g.radius
RULE = os.environ.get('CLAIM_RULE', 'nearest')
base = PlateSim(g, seed=1, params={'claim_rule': RULE})
p = base.p


def setup(axis):
    sim = base
    sim.t = 0.
    side = g.xyz@axis >= 0
    pls = []
    for k, m in enumerate((side, ~side)):
        pl = Plate(1000+k, g.size, axis, 0.)
        pl.mask = m.copy()
        pl.thick[:] = p['ocean_thick_m']
        pl.born[:] = -100.
        pls.append(pl)
    sim.plates = pls
    sim.polarity = {}
    for att in ('consumed_pending', 'dock_pending', 'dock_area_pending'):
        if getattr(sim, att, None) is not None:
            setattr(sim, att, np.zeros(g.size))
    sim._forward_cache = {}
    sim.compose_from_plates()
    return sim


def step(sim, rots):
    sim._forward_cache = {}
    for pl, Rm in zip(sim.plates, rots):
        pl.Q = Rm@pl.Q
    sim.t += p['dt_myr']
    idx, claimed = sim._claims()
    sim._claim_idx = idx
    sim._world_from(idx, claimed, record=True)
    created = float(a[sim.new_crust].sum())
    over = float(a[claimed.sum(0) >= 2].sum())
    m0 = [pl.mask.copy() for pl in sim.plates]
    z = np.zeros(g.size)
    sim._update_rasters(z, idx, z.copy(), z.copy())
    consumed = sum(float(a[m & ~pl.mask].sum()) for m, pl in zip(m0, sim.plates))
    added = sum(float(a[~m & pl.mask].sum()) for m, pl in zip(m0, sim.plates))
    sim.plates = [pl for pl in sim.plates if pl.mask.any()]
    return created, over, consumed, added


if __name__ == '__main__':
    rows = []
    for raw in AXES:
        axis = np.array(raw, float)/np.linalg.norm(raw)
        e = np.cross(axis, [1., 0., 0.] if abs(axis[0]) < .9 else [0., 1., 0.])
        e /= np.linalg.norm(e)                                # a pole on the boundary
        for v in speeds:
            th = v*1e-2*p['dt_myr']*1e6/R                     # each plate's angle per step
            analytic = 2*R**2*(2*th)                          # gross opening per step under 'opening' (m^2)
            for motion in ('co-rotation', 'shear', 'opening'):
                if motion == 'co-rotation':
                    rots = [fields.rotation(axis, th)]*2
                elif motion == 'shear':
                    rots = [fields.rotation(axis, th), fields.rotation(axis, -th)]
                else:
                    rots = [fields.rotation(e, th), fields.rotation(e, -th)]
                sim = setup(axis)
                per = np.array([step(sim, rots) for _ in range(steps)])
                young = float(a[sim.world['born'] > 0].sum())
                r = dict(axis=raw, speed_cm_yr=v, motion=motion, steps=steps, analytic_open_km2_step=analytic/1e6,
                         created_km2_step=per[:, 0].mean()/1e6, overlap_km2_step=per[:, 1].mean()/1e6,
                         consumed_km2_step=per[:, 2].mean()/1e6, consumed_last_half_km2_step=per[steps//2:, 2].mean()/1e6,
                         young_km2_end=young/1e6, young_by_step_km2=[], created_series_km2=(per[:, 0]/1e6).round(0).tolist())
                rows.append(r)
                print(f"{str(raw):11s} {v:3.0f} cm/yr {motion:11s} created {r['created_km2_step']:9.0f} km2/step "
                      f"({r['created_km2_step']/r['analytic_open_km2_step']*100:6.1f}% of opening {r['analytic_open_km2_step']:7.0f}) "
                      f"overlap {r['overlap_km2_step']:9.0f} consumed {r['consumed_km2_step']:9.0f} (last half {r['consumed_last_half_km2_step']:9.0f}) "
                      f"young at end {young/1e6:10.0f} km2", flush=True)
    Path(__file__).with_name(f'fixture-n{n}{"" if RULE == "nearest" else "-"+RULE}.json').write_text(json.dumps(rows, indent=1))
