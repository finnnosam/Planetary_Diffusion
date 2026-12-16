"""Replay the exact reference, shift only the modern origin and test time reversal."""
from pathlib import Path
import sys

import numpy as np
import pygplates as pg

sys.path.insert(0,str(Path(__file__).resolve().parents[1]/'precheck-p217-welds'))
from finish import OUT as RUN, BASE, distance, grid, history, load, save, strict
from collect import ROOT, CACHE
from reference import seeds
from scripts.historical_start import reconstruction
from planet_grid.paths import OUTPUTS

OUT = OUTPUTS/'earth-divergence-221'
END = 150


def sample():
    cells,xyz = seeds()
    tr = load('tracks',RUN)
    strict(tr,history(tr))
    topo = load('topology')
    for a in [topo,tr]:
        np.testing.assert_array_equal(a['cells'],cells)
    with np.load(RUN/'fields.npz') as f:
        atlas = f['world'][END//5]
    d = distance(tr['pos'][END],topo['xyz'][END])
    use = np.flatnonzero(np.isfinite(d+atlas[:,0]))
    assert len(use)==16724 and (d[use]>250).sum()==491
    return cells,xyz,tr,topo,use


def reconstruct(engine,xyz,t0):
    path = engine.reconstruct_geometry(pg.MultiPointOnSphere(xyz.tolist()), initial_time=t0,
                                       oldest_time=END, youngest_time=0, time_increment=1)
    pos = np.full((END+1,*xyz.shape),np.nan)
    pid = np.full(pos.shape[:2],-1,np.int32)
    kind = np.zeros_like(pid,dtype='u1')
    ok = np.ones(len(xyz),bool)
    for t in (range(END+1) if not t0 else range(END,-1,-1)):
        pts = path.get_geometry_points(t,return_inactive_points=True)
        loc = path.get_topology_point_locations(t,return_inactive_points=True)
        if pts is None:
            break
        for k in np.flatnonzero(ok):
            p = loc[k]
            if pts[k] is None or p is None or p.not_located_in_resolved_topology():
                ok[k] = False
                continue
            pos[t,k] = pts[k].to_xyz()
            b = p.located_in_resolved_boundary()
            if b:
                kind[t,k] = 1
            else:
                block = p.located_in_resolved_network_rigid_block()
                kind[t,k] = 2 if block else 3
                b = block[1] if block else p.located_in_resolved_network_deforming_region()
            pid[t,k] = b.get_feature().get_reconstruction_plate_id()
        if t%25==0:
            print(t0,t,ok.sum(),flush=True)
    return pos,pid,kind


if __name__=='__main__':
    OUT.mkdir(exist_ok=True)
    cells,xyz,tr,topo,use = sample()
    rot,features = reconstruction()
    eng = pg.TopologicalModel(features,rot,topological_snapshot_cache_size=2)
    n = len(use)
    pos,pid,kind = reconstruct(eng,np.vstack([xyz[use],tr['pos'][0,use]]),0)
    # Multipoint ordering can change numerical triangulation near network
    # boundaries. Keep the original reference for all measured differences.
    drift = distance(pos[:,:n],topo['xyz'][:END+1,use])
    changed = (kind[:,:n]==3)!=topo['deform'][:END+1,use]
    print('check',np.max(drift),np.sum(drift.max(0)>.01),changed.sum())
    np.savez_compressed(OUT/'locations.npz',use=use,pid=pid[:,:n],kind=kind[:,:n],shift=pos[:,n:],
                        shift_pid=pid[:,n:],shift_kind=kind[:,n:],drift=drift,changed=changed)
    fwd,fp,fk = reconstruct(eng,topo['xyz'][END,use],END)
    np.savez_compressed(OUT/'forward.npz',use=use,pos=fwd,pid=fp,kind=fk)
