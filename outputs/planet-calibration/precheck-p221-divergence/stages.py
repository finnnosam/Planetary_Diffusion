"""Read the original forward stage at t+1 and apply its inverse to both tracks at t."""
import json
import numpy as np
from locations import CACHE, END, OUT, ROOT, sample, distance
from collect import RUN
from planet_grid.fields import nearest_nodes, rotation
from planet_grid.sphere_graph import CubeSphere
from scripts.earth_forced import load_stage


def apply(r,x):
    return np.einsum('nji,nj->ni',r,x)


def main():
    OUT.mkdir(exist_ok=True)
    cells,xyz,tr,topo,use = sample()
    g = CubeSphere(217)
    source = {d['age']:d['hash'] for d in json.loads((ROOT/RUN/'response.json').read_text())}
    ref,s = topo['xyz'][:END+1,use],tr['pos'][:END+1,use]
    daily = []
    for i in range(END):
        age = i+1
        # The younger state has the carrier used in this step. Attachments
        # occurred before its rotation at the older end of the step.
        host = tr['host'][i,use]
        with np.load(CACHE/f'{i:03}.npz') as f:
            assert str(f['digest'])==source[i]
            slot = np.searchsorted(f['ids'],tr['key'][i,use]//g.size)
            np.testing.assert_array_equal(f['host'][slot],host)
            r = (f['Q']@f['before'].transpose(0,2,1))[slot]
        back = apply(r,s[i])
        jump = distance(back,s[age])
        np.testing.assert_allclose(jump,tr['jump'][i,use],atol=1e-4)
        defect = distance(apply(r,ref[i]),ref[age])
        labels,vectors,_ = load_stage(ROOT/'stages',age,g)
        ids = np.array(sorted(vectors))
        matrices = []
        for k in ids:
            v = vectors[k]
            a = np.linalg.norm(v)
            matrices.append(rotation(v/a,a) if a else np.eye(3))
        ix = np.searchsorted(ids,host)
        np.testing.assert_array_equal(ids[ix],host)
        np.testing.assert_allclose(np.array(matrices)[ix],r,atol=1e-8,rtol=0)
        with np.load(ROOT/'stages'/f'{age:03}.npz') as f:
            raw,net,v = f['owner'],f['network'],f['velocity']
        cell = nearest_nodes(g,s[age])
        before = nearest_nodes(g,back)
        here = nearest_nodes(g,ref[age])
        speeds = np.full((g.size,3),np.nan)
        speeds[net] = v
        omega = np.array([vectors[k] for k in ids])
        velocity = np.cross(omega[ix],g.xyz[before])*g.radius/1e3
        target = labels[cell]
        ideal = np.array(matrices)[np.searchsorted(ids,labels[here])]
        daily.append(dict(host=host,defect=defect,jump=jump,target=target,raw=raw[cell],
                          after=labels[before],ref_raw=raw[here],ref_target=labels[here],
                          assigned_defect=distance(apply(ideal,ref[i]),ref[age]),
                          network_error=np.linalg.norm(velocity-speeds[before],axis=1),
                          net=np.isin(cell,net),ref_net=np.isin(here,net)))
        if age%25==0:
            print(age)
    np.savez_compressed(OUT/'stages.npz',use=use,**{k:np.stack([d[k] for d in daily]) for k in daily[0]})


if __name__=='__main__':
    main()
