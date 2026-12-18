"""Mass-weighted arrival, survival and depth budgets for both marker samplings."""
import numpy as np
from run256 import OUT,CODES,MODES,save,DEPTHS
from groups248 import centroid


def sample(code,mode):
    dest = OUT/f'{code}-{mode}'
    with np.load(dest/'entry.npz') as f:
        d = {k:np.tile(f[k],(5,)+(1,)*(f[k].ndim-1)) for k in f.files}
    with np.load(dest/'markers.npz') as f:
        d.update(dict(f))
    if mode=='control':
        with np.load(dest/'small.npz') as f:
            for k in ('depth','pos','hit','ledger'):
                err = abs(d[k]-f[k]).max()
                print(code,k,err)
                assert err<.001
    z,h = d['depth'],d['hit']
    iza = d['donor']==926
    cuts = dict(all=iza,old=iza&(d['burial']>=75),recent=iza&(d['burial']<75),far=~iza)
    for name in ('old','recent'):
        cuts[name+'301'] = cuts[name]&(d['host']==301)
    for n in range(50,100,5):
        cuts[str(n)] = iza&(d['burial']>=n)&(d['burial']<n+5)
    cells = np.arange(len(z))>=len(z)//5
    for name,mask in cuts.items():
        for kind,take in [('point',mask&~cells),('cell',mask&cells)]:
            if not take.any():
                continue
            w = d['mass']*take
            def mean(x,k=True):
                a = w*k
                return np.average(x,weights=a,axis=0) if a.sum() else np.nan
            row = dict(code=code,mode=mode,group=name,kind=kind,mass=w.sum()/(4 if kind=='cell' else 1),
                       depth=mean(z),entry=mean(d['start']),burial=mean(d['burial']),err=d['error'][take].max())
            for j,top in enumerate(DEPTHS):
                did = h[:,j]>=0
                row[f'z{top}'] = mean(z>=top)
                row[f'hit{top}'] = mean(did)
                row[f't{top}'] = mean(d['start']-h[:,j],did)
            deep = z>=2100
            for key in ('pos','cross','initial','start','depth','burial'):
                if key in ('pos','cross'):
                    v = mean(d[key],deep)
                    lon,lat = centroid(v) if np.isfinite(v).all() else (np.nan,np.nan)
                    row[key+'lon'],row[key+'lat'] = lon%360,lat
                else:
                    row[key+'2100'] = mean(d[key],deep)
            for j,key in enumerate(('own','other','upper','sheet','volume')):
                row[key] = mean(d['ledger'][:,j],deep)
            row['net'] = row['depth2100']-row['initial2100']
            if np.isfinite(row['net']):
                assert abs(row['net']-sum(row[k] for k in ('own','other','upper','sheet','volume')))<.001
            yield row


if __name__=='__main__':
    save(OUT/'markers.csv',[r for code in CODES for mode in MODES for r in sample(code,mode)])
