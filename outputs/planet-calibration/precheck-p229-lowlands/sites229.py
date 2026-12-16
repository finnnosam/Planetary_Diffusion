"""Extend the previous modern sample without changing the four original footprints."""
from pathlib import Path
import sys

import numpy as np

sys.path.insert(0,str(Path(__file__).resolve().parents[1]/'precheck-p228-history'))
from trace228 import ARMS, OUT as HISTORY, OUTPUTS, POINTS, trace
from reference import seeds
from measure import grid
from scripts.earth_history import read_earth

OUT = OUTPUTS/'earth-lowlands-229'
NAMES = ('Australia','Amazon','Parana','Europe','North America')


def sites():
    cells,xyz = seeds()
    x,y = cells%360-179.5,89.5-cells//360
    i = np.flatnonzero((x>=-105)&(x<-80)&(y>=29)&(y<55))
    with np.load(POINTS) as p:
        n = len(p['site'])
        extra = dict(site=i+1,xyz=xyz[i],cells=cells[i],area=grid(180).area[cells[i]]/1e6,
                     region=np.full(len(i),4))
        a = {k:np.concatenate([p[k],v]) for k,v in extra.items()}
    assert len(np.unique(a['site']))==len(a['site'])
    a['height'] = read_earth(0).ravel()[a['cells']]
    assert (a['height']>0).all() and (a['height'][:n]<=200).all()
    OUT.mkdir(exist_ok=True)
    np.savez_compressed(OUT/'sites.npz',**a)
    return n


def masks(a):
    x,y = a['cells']%360-179.5,89.5-a['cells']//360
    result = {name:(a['region']==i)&(a['height']<=200) for i,name in enumerate(NAMES)}
    wide = a['region']==4
    result['Mississippi'] = result['North America']&(x>=-100)&(x<-87)&(y>=30)&(y<47)
    result['Central 500'] = wide&(a['height']<=500)
    result['Central all'] = wide
    return result


def inputs():
    a = dict(np.load(OUT/'sites.npz'))
    tracks = {arm:dict(np.load(OUT/(arm+'-tracks.npz'))) for arm in ARMS}
    for tr in tracks.values():
        np.testing.assert_array_equal(tr['site'],a['site'])
        np.testing.assert_array_equal(tr['key']>=0,np.isfinite(tr['ground']))
    return a,tracks,masks(a)


if __name__=='__main__':
    n = sites()
    for arm in ARMS:
        tr = trace(arm,points=OUT/'sites.npz',destination=OUT)
        with np.load(HISTORY/(arm+'-tracks.npz')) as old:
            for k,v in tr.items():
                np.testing.assert_array_equal(v if k=='sea' else v[:n] if v.ndim==1 else v[:,:n],old[k])
