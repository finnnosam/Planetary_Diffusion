"""Area-weighted paired differences at the start and away from transfers and collision input."""
import json
import numpy as np
from history import OUT, NAMES, controls, restored
from prior import label


def regression(g,ok,x,y):
    a = g.area[ok]
    x,y = x[ok],y[ok]
    dx = x-np.average(x,weights=a)
    dy = y-np.average(y,weights=a)
    cov = (a*dx)@dy
    return dict(area=a.sum()/1e12,slope=cov/((a*dx)@dx),
                corr=cov/np.sqrt(((a*dx)@dx)*((a*dy)@dy)),rms=np.sqrt(np.average(y*y,weights=a)))


def compare(name):
    root = controls(name)[0]
    s,_ = restored(root,None,True)
    m = s.mantle
    field = m._knots_at(m.unplaced,-250)
    land = s.world['cont']
    with np.load(root/'relief.npz') as a,np.load(OUT/label(name,True,0)/'relief.npz') as b:
        delta = a['thick']-b['thick']
    r = dict(initial=regression(s.g,land,field,delta))
    for draw in range(3 if name=='attached' else 1):
        ordinary,mean = (OUT/label(name,k,draw)/'210.npz' for k in (False,True))
        with np.load(ordinary) as a,np.load(mean) as b:
            stable = a['matched']&b['matched']
            for d in (a,b):
                stable &= (d['hit']==0)&(d['moved']==0)
            # Compare the two unaltered initial fields as a consistency check,
            # not a unique identifier for any individual plate site.
            ok = stable & (a['thermal']==b['thermal']) & (a['sed']==b['sed'])
            x = a['dyn']-b['dyn']
            r[draw] = dict(stable=s.g.area[stable].sum()/1e12)
            for k in ('current_z','current_dyn','current_thick'):
                r[draw][k] = regression(s.g,ok,x,a[k]-b[k])
            print(name,draw,'initial',r['initial'],'end',r[draw])
    return r


if __name__=='__main__':
    result = {n:compare(n) for n in NAMES}
    (OUT/'imprint.json').write_text(json.dumps(result,indent=2,allow_nan=False))
