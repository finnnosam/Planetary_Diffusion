"""Recover swept areas absent from the older thermal archive."""
from pathlib import Path
import sys
sys.path.insert(0,str(Path(__file__).resolve().parents[1]/'precheck-p266-plumes'))
from heat266 import np,CODES,supply,run,OUT as LAST
from pulse264 import DRIFT,inputs,R,mf,D,W,CUT
from wall262 import Grid,LIMIT,C

OUT = LAST.parent/'earth-displacement-267'
OUT.mkdir(exist_ok=True)


def older():
    from unittest.mock import patch
    from older261 import em,pg,CubeSphere
    model = pg.RotationModel(str(em.FILES/'optimisation/1000_0_rotfile_MantleOpt.rot'))
    features = [pg.FeatureCollection(str(p)) for p in sorted((em.FILES/'Topologies').glob('*.gpml'))]
    rot,info = em.frame(model,CubeSphere(217),DRIFT.parent/'earth-history-173/initial.npz')
    assert max(info['residual_deg'].values())<2.
    result = []
    original = em.thermal_mass_excess
    with np.load(DRIFT/'older.npz') as saved:
        for t in range(500,250,-5):
            density = []
            def capture(*args):
                density.append(original(*args))
                return density[-1]
            with patch.object(em,'thermal_mass_excess',capture):
                fields,_ = em.trenches(model,features,t,rot)
            keys = ('pos','direction','mass','speed')
            old = [saved[str(t)+k] for k in keys]
            def order(items):
                return np.lexsort(np.column_stack(items).round(10).T[::-1])
            perm = order(fields)[np.argsort(order(old))]
            for target,v in zip(old,fields):
                np.testing.assert_allclose(target,v[perm],rtol=1.e-10,atol=1.e-12)
            mass = old[2]
            keep = mass>0
            result.extend([mass[keep]/density[0][perm][keep]]*5)
            if t%50==0:
                print(t,flush=True)
    np.save(OUT/'area.npy',np.concatenate(result))


def areas(code,d):
    a = np.r_[inputs(code)['area'],np.load(OUT/'area.npy')]
    assert len(a)==len(d['mass']) and np.all(a>0)
    return a


if __name__=='__main__':
    for code in CODES:
        a = inputs(code)['area']
        print(code,len(a),a.sum()/250.e12,a.min(),a.max(),flush=True)
    older()
    for code in CODES:
        print(code,areas(code,supply(code,500)).sum()/500.e12)
