"""Check the archived pair, observational host, and dated reconstructed trenches."""
import numpy as np
from run257 import PRIOR,OUT,dest,save,masks
from path250 import load
from run249 import OUT as SUPPLEMENT
from match244 import data,nearest,select
from earth244 import PATHS
from control242 import records
from compare234 import ledger,coords


def motion(d,corrected=None):
    old = records(PATHS['local'],[250])
    known = np.zeros(len(d['mass']),bool)
    stage = d['burial']+np.isin(d['source'],[1,5])
    same = np.zeros(len(known),bool)
    for start,end in ((64,58),(100,93),(232,103)):
        current = ledger(PRIOR/f'branch-{start}',start,end,prior_rows=old)
        ix = np.flatnonzero((d['confirmation']<start)&(d['confirmation']>=end))
        np.testing.assert_array_equal(current['mass'],d['mass'][ix])
        seen = np.isfinite(current['front_time'])
        known[ix] = seen
        if corrected is not None:
            for k in ('donor','host'):
                valid = seen&(current[k]>=0)
                corrected[k][ix[valid]] = current[k][valid]
        same[ix] = select(current,(902,101))
        np.testing.assert_array_equal(stage[ix[seen]],-current['front_time'][seen])
    return known,same,stage


def sites():
    d = load('local')
    known,same,stage = motion(d)
    with np.load(PRIOR/'local-control/origin.npz') as f:
        deep = f['ans'][:,1]
        accepted = f['enter']>=0
        np.testing.assert_array_equal(d['mass'],f['mass'])
    with np.load(dest('local',48)/'source.npz') as f:
        np.testing.assert_array_equal(f['mass'],d['mass'][accepted])
    e = data('earth')
    ref = select(e,(902,101))
    with np.load(SUPPLEMENT/'supplement.npz') as f:
        sel = (f['sub_pid']==902)&(f['over_pid']==101)&(f['conv_mm_yr']>0)&np.isfinite(f['age'])
        extra = dict(burial=f['t'][sel],pos=f['xyz'][sel],age=f['age'][sel],speed=f['conv_mm_yr'][sel]/1000)
    target = {k:np.concatenate((e[k][ref],v)) for k,v in extra.items()}
    ids = np.flatnonzero(accepted&select(d,(902,101)))
    for date,t in [('burial',d['burial']),('stage',stage)]:
        idx,km = nearest(dict(pos=d['pos'][ids]),target,t[ids],np.ones(len(target['age']),bool))
        for a in range(0,250,25):
            band = (d['burial'][ids]>=a)&(d['burial'][ids]<a+25)
            for name,weights in [('input',d['mass']),('atlantic',deep)]:
                w = weights[ids]*band
                if w.sum()==0:
                    continue
                ok = (idx>=0)&(km<=150)&band
                def frac(sel):
                    return w[sel].sum()/w.sum()
                row = dict(lo=a,group=name,clock=date,mass=w.sum(),near=frac(ok),
                           known=frac(known[ids]),mismatch=frac(known[ids]&~same[ids]),
                           supplement=frac(ok&(idx>=ref.sum())))
                fields = ('t','lon','lat','km','age','grid','speed','reference')
                if w[ok].sum():
                    i = np.argmax(w*ok)
                    j,k = ids[i],idx[i]
                    x,y = coords(d['pos'][[j]])
                    values = (t[j],x[0],y[0],km[i],d['age'][j],target['age'][k],
                              d['speed'][j]*1000,target['speed'][k]*1000)
                else:
                    values = [np.nan]*len(fields)
                yield dict(**row,**dict(zip(fields,values,strict=True)))


if __name__=='__main__':
    save(OUT/'sites.csv',list(sites()))
