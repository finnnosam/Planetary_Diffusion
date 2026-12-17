"""Coupled 85 Ma branches, with diagnostics at the same moving sites."""
import json
from pathlib import Path
import sys
from unittest.mock import patch

import numpy as np
from planet_tectonics import mantle_flow as mf
from planet_grid.fields import nearest_nodes

sys.path.insert(0,str(Path(__file__).resolve().parents[1]/'precheck-p232-gravity'))
from replay232 import ADOPTED, ROOT, initializer, forced, win, OUTPUTS, save, diagnostics
from fixed230 import lower_mantle_depth
from maps230 import equirect_nodes, reduce_grid, marine_surface, grid

OUT = OUTPUTS/'earth-transport-233'
ADVANCE = mf.SlabRecord.advance


def step(r, dt_myr, radius, arrival, profile, crossings):
    old = r.z < mf.Z_660_M
    elapsed = np.full(r.size, dt_myr*1e6)
    if arrival is not None:
        new = r.z == 0
        elapsed[new] = (arrival-r.born[new])*1e6
    vz = r.speed[old]*r.sd
    elapsed[old] -= np.where(vz>0,(mf.Z_660_M-r.z[old])/np.maximum(vz,1.e-30),np.inf)
    speed = r.v_lm
    if crossings is not None:
        assert arrival is not None
        hit = old & (elapsed>=0)
        angle = (mf.Z_660_M-r.z[hit,None])*r.cd/r.sd/radius
        pos = np.cos(angle)*r.pos[hit]+np.sin(angle)*r.dirn[hit]
        crossings.append(np.column_stack([elapsed[hit]/1e6-arrival,
                         r.mass[hit],r.born[hit],r.speed[hit]*r.sd,pos]))
    if profile:
        r.v_lm = 0.
    try:
        ADVANCE(r,dt_myr,radius,arrival=arrival)
    finally:
        r.v_lm = speed
    if profile:
        lm = r.z >= mf.Z_660_M
        r.z[lm] = lower_mantle_depth(r.z[lm],elapsed[lm])
    if profile:
        out = r.z>=mf.Z_EXIT_M
        if out.any():
            r.exited_kg += float(r.mass[out].sum())
            r._take(~out)


def run(arm):
    assert arm in ('control','profile','drift','fine')
    base = OUT/arm
    base.mkdir(parents=True,exist_ok=True)
    old = ADOPTED/'lagged'
    h = {r['age']:r for r in map(json.loads,(old/'history.jsonl').read_text().splitlines())}
    with patch.object(forced,'_restore_driver',initializer):
        sim,hosts = forced.resume(ROOT,85,old)
    assert sim.retain_continents and sim.conserve_refills
    f = sim.mantle.flow
    r = f.record
    assert r.v_lm == .012
    tr = dict(np.load(ADOPTED/'lagged-tracks.npz'))
    idx = equirect_nodes(sim.g,720)
    earth = grid(180)
    rows, crossings = [], []
    ground = np.full_like(tr['ground'][:86],np.nan)
    dyn = ground.copy()
    def advance(record,dt_myr,radius,*,arrival=None):
        if arm in ('drift','fine'):
            drift.prepare()
        step(record,dt_myr,radius,arrival,arm=='profile',crossings)
        if arm in ('drift','fine'):
            drift.move(record,dt_myr,arrival)
    if arm in ('drift','fine'):
        from drift233 import Drift
        drift = Drift(f,fine=arm=='fine')
    for t in range(85,74 if arm=='fine' else -1,-1):
        if t<85:
            with patch.object(mf.SlabRecord,'advance',advance):
                hosts,_ = forced.drive(sim,hosts,ROOT/'stages',t+1)
        water = win.water(sim)
        digest = win.digest(sim.state())
        if arm=='control' or t==85:
            assert digest==h[t]['digest'],t
        row = diagnostics(sim)
        live = tr['key'][t]>=0
        j = nearest_nodes(sim.g,tr['pos'][t,live])
        raw = sim._surface[1]
        ground[t,live] = raw[j]+sim.sea_level
        dyn[t,live] = sim.dyn[j]
        if arm=='control':
            np.testing.assert_allclose(ground[t],tr['ground'][t],atol=.002)
        rows.append(dict(age=t,sea=float(sim.sea_level),water=water,digest=digest,
                         peak=float(np.max(raw)),**row))
        if t%5==0:
            loads = r.layer_loads(f.z_cut,len(f.radii),sim.g.radius,f.lmax,factor=f.factor)
            np.testing.assert_allclose(f.kernels.surface(loads)[0]/f.rho_m,f.H,atol=1.e-7)
            z = reduce_grid(raw[idx],4).ravel()
            extra = dict(pos=r.pos,mass=r.mass,z=r.z,born=r.born) if t in (85,0) else {}
            np.savez_compressed(base/f'{t:03}.npz',loads=loads,radii=f.radii,raw=z,
                                marine=marine_surface(z,earth)[0],**extra)
            print(arm,t,round(row['rms'],2),r.size,flush=True)
            save(base/'history.csv',rows)
            np.savez_compressed(base/'tracks.npz',ground=ground,dyn=dyn)
    np.savez_compressed(base/'crossings.npz',flow=np.vstack(crossings))
    if arm in ('drift','fine'):
        save(base/'speed.csv',drift.rows)


if __name__=='__main__':
    run(sys.argv[1])
