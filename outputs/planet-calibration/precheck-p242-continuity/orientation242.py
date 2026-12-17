"""Check inference against withheld directions on the resolved trench samples.

Evaluate at the exact reference locations. This measures the kinematic
hypothesis only, without rasterization, claim or burial requirements.
"""
from types import SimpleNamespace
import numpy as np
from control242 import ROOT, OUT, save
from compare234 import E3
from planet_grid.sphere_graph import CubeSphere
from planet_grid.fields import rotation
from scripts.earth_contacts import Contacts


def check():
    g = CubeSphere(217)
    with np.load(E3/'trenches.npz') as f:
        reference = dict(f)
    rows = []
    for age in range(240,0,-1):
        with np.load(ROOT/f'stages/{age:03}.npz') as f:
            rotations = {}
            for pid,omega in zip(f['ids'],f['omega'],strict=True):
                angle = np.linalg.norm(omega)
                rotations[pid] = rotation(omega/angle,angle) if angle else np.eye(3)
        primary = {i:i for i in rotations}
        c = Contacts(SimpleNamespace(g=g),age,primary,rotations,None,{},'trench')
        use = np.flatnonzero(reference['t']==age-1)
        c.g = SimpleNamespace(xyz=reference['xyz'][use])
        lower,upper = [reference[k][use] for k in ('sub_pid','over_pid')]
        closing = reference['conv_mm_yr'][use]>0
        length = reference['length_km'][use]
        for a,b in sorted(set(zip(lower,upper))):
            for active in (True,False):
                j = np.flatnonzero((lower==a)&(upper==b)&(closing==active))
                if not len(j):
                    continue
                vote = c.upper(j,a,b)
                rows.append(dict(t=age-1,lower=a,upper=b,closing=int(active),total=length[j].sum(),
                                 correct=length[j[vote==b]].sum(),wrong=length[j[vote==a]].sum(),
                                 unresolved=length[j[vote<0]].sum()))
        if age%20==1:
            print(age-1,flush=True)
    save(OUT/'orientation.csv',rows)
    for active in (True,False):
        results = np.array([[r[k] for k in ('total','correct','wrong','unresolved')] for r in rows
                            if r['closing']==active]).sum(0)
        print(active,results,results/results[0])


if __name__=='__main__':
    check()
