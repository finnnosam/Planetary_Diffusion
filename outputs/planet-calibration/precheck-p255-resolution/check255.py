"""Independent Green function check. Match solutions from both sides at the load."""
import numpy as np
from run255 import Thermal, OUT, save, R
from flow245 import B, SEC, mf


def columns(k,l,points):
    # Free slip and impermeable ends. Unknowns are horizontal speed and
    # radial stress at each boundary. March on each viscosity interval.
    result = []
    for reverse in (False,True):
        x = np.eye(4)[:,1:3]
        start = k.a if reverse else k.c
        rows = {}
        for end in sorted(set([*points,*k.tops,k.c]),reverse=reverse):
            if end!=start:
                eta = k.eta[np.searchsorted(k.tops,(start+end)/2)]
                x = mf.propagator_eig(l,eta/mf.ETA0,np.log(end/start))@x
            rows[end] = x
            start = end
        result.append(rows)
    return result


def check(refine):
    g = Thermal(48,refine,24)
    r = np.r_[g.r,B]
    for l in range(1,25):
        below,above = columns(g.p,l,np.r_[g.faces,r])
        bot = np.stack([below[a][0] for a in g.faces])
        top = np.stack([above[a][0] for a in g.faces])
        ref = []
        for a in r:
            # Upper state minus lower state is the applied traction.
            m = np.column_stack((-below[a],above[a]))
            w = np.linalg.solve(m,[0.,0.,a*mf.G/mf.ETA0,0.])
            ref.append(np.where(g.faces>a,top@w[2:],bot@w[:2]))
        ref = np.array(ref).T*g.faces[:,None]**2*SEC/(l*(l+1))
        delta = abs(g.k[:,l]-ref)
        ratio = delta.max()/abs(ref).max()
        assert ratio<1.e-5,(l,ratio)
        yield dict(cells=len(g.faces)-1,degree=l,error=ratio)


if __name__=='__main__':
    rows = [row for r in (1,2) for row in check(r)]
    save(OUT/'kernel.csv',rows)
    print(max(rows,key=lambda r:r['error']))
