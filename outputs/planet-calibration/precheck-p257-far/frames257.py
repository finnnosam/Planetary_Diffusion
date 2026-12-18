"""Global changes of mantle coordinates anchored on coeval continental rotations."""
import numpy as np
import pygplates as pg
from run257 import OUT,save
from scripts.earth_mantle import FILES
from path250 import reconstruction,spin

TIES = (701,101,201,301,501,601,801)


def matrix(q):
    return np.column_stack([(q*pg.PointOnSphere(*x)).to_xyz() for x in np.eye(3)])


def relative(a,b,t,k):
    first,second = [m.get_rotation(float(t),k,use_identity_for_missing_plate_ids=False)
                    for m in (a,b)]
    assert first is not None and second is not None
    return second*first.get_inverse()


def calculate():
    a,_ = reconstruction()
    b = pg.RotationModel(str(FILES/'optimisation/1000_0_rotfile_MantleOpt.rot'))
    rows = []
    for tie in TIES[:2]:
        rot,axis,angle = [],[],[]
        prev = pg.FiniteRotation()
        for t in range(251):
            q = relative(a,b,t,tie)
            rot.append(matrix(q))
            # Use both sine and cosine for small incremental angles.
            step = rot[-1]@matrix(prev).T
            u = (step-step.T)[[2,0,1],[1,2,0]]
            size = np.linalg.norm(u)
            v = np.arctan2(size,np.trace(step)-1)
            assert v<np.pi/2
            axis.append(u/size if size else np.array([1.,0.,0.]))
            angle.append(v)
            test = spin(matrix(prev).T,np.array(axis[-1]),v).T
            np.testing.assert_allclose(test,rot[-1],atol=1.e-12,rtol=0.)
            prev = q
            def degrees(r):
                return np.degrees(np.arccos(np.clip((np.trace(matrix(r))-1)/2,-1,1)))
            rows.append(dict(tie=tie,t=t,angle=degrees(q),step=np.degrees(abs(v)),
                             **{f'r{k}':degrees(relative(a,b,t,k)*q.get_inverse()) for k in TIES}))
        np.testing.assert_allclose(rot[0],np.eye(3),atol=1.e-12)
        np.savez(OUT/f'tie-{tie}.npz',rot=rot,axis=axis,angle=angle)
    save(OUT/'frames.csv',rows)


def moved(points,age,data):
    assert np.min(age)>=0 and np.max(age)<=250
    t = np.floor(age).astype(int)
    x = np.einsum('nij,nj->ni',data['rot'][t],points)
    nxt = np.minimum(250,t+1)
    return spin(x,data['axis'][nxt],data['angle'][nxt]*(age-t))


def change(e,g,tie):
    with np.load(OUT/f'tie-{tie}.npz') as f:
        data = dict(f)
    keep = e.enter>=0
    e.cross[keep] = moved(e.cross[keep],e.when[keep],data)
    np.testing.assert_allclose(np.linalg.norm(e.cross[keep],axis=1),1.,atol=1.e-12)
    e.bins = g.bin(e.cross)
    original = e.upper
    def upper(t):
        p,j,m = original(t)
        return p@data['rot'][t].T,j,m
    e.upper = upper


if __name__=='__main__':
    calculate()
