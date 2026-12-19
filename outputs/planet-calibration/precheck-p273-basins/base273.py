"""Shared Earth fields and reconstructed trench samples."""
from pathlib import Path
import sys
sys.path.insert(0,str(Path(__file__).resolve().parents[1]/'precheck-p272-limiter'))
from base272 import OUT as PREV, LAST, CODES, np, mf, save, read
from trenches272 import TIMES, DEPTH, Study, W, D, coords
from coverage269 import E3
from planet_grid.paths import DATA

OUT = PREV.parent/'earth-basins-273'
OUT.mkdir(exist_ok=True)
sys.path.insert(0,str(E3))
CUTOFF = 6371*np.pi/180*.1
STAGES = dict(middle=(1300,1600,[80],[70,90]),deep=(1800,2300,[170,180,190],[100,110,120,130]))


def fields():
    s = Study()
    maps = dict(s.obs)
    for label,folder,n in [('minmod',LAST,48),('superbee',PREV/'superbee',48),
                           ('superbee',PREV/'superbee',56)]:
        for code in CODES:
            with np.load(folder/f'{code}-exchange-{n}-52.npz') as f:
                maps[f'{code}-{label}-{n}'] = f['x'][0]
    layers = np.abs(s.g.z[None,:]/1000-DEPTH[:,None])<50
    assert (layers.sum(1)==2).all()
    low = (D>=2)&(D<=8)
    a = np.stack([(layers@x)*low/1.e5 for x in maps.values()])
    a /= np.sqrt((abs(a)**2@W)/(4*np.pi))[:,:,None]
    return list(maps),a


def samples(path,ages=None,times=TIMES):
    with np.load(path) as f:
        j = np.isin(f['t'],times)
        if ages is not None:
            with np.load(ages) as age:
                a = age['age_myr'][j]
        else:
            a = f['age'][j] if 'age' in f else np.full(j.sum(),np.nan)
        return dict(t=f['t'][j],p=f['xyz'][j],donor=f['sub_pid'][j],host=f['over_pid'][j],
                    speed=f['conv_mm_yr'][j],length=f['length_km'][j],age=a)


def reference():
    return samples(E3/'trenches.npz',E3/'ages.npz')


def union(data):
    extra = samples(OUT.parent/'earth-drivers-249/supplement.npz')
    return {k:np.concatenate([a,extra[k]]) for k,a in data.items()}
