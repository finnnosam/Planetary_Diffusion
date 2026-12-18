"""Attribute changes in reconstructed convergence on matched younger 926/301 events."""
import numpy as np
from run255 import OUT, read, save
from path250 import load, reconstruction
from match244 import data, select, nearest
from hosts254 import velocity


def rates(d,ref,model,lo,hi,residuals):
    pair = (926,301)
    j = np.flatnonzero(select(d,pair)&(d['burial']>=lo)&(d['burial']<hi))
    ix,km = nearest(dict(pos=d['pos'][j]),ref,d['burial'][j],select(ref,pair))
    a,b = j[km<=150],ix[km<=150]
    fields = {k:np.zeros(len(a)) for k in ('mapped','moved','turned','next_stage','saved')}
    for t in np.unique(d['burial'][a]):
        pick = d['burial'][a]==t
        i,k = a[pick],b[pick]
        p,q = ref['pos'][k],d['pos'][i]
        old,new = ref['direction'][k],d['direction'][i]
        def speed(stage,x):
            v = velocity(model,926,stage,x)-velocity(model,301,stage,x)
            return v
        # Rotate each old normal along the shortest arc from p to q.
        normal = old-((old*q).sum(1)/(1+(p*q).sum(1)))[:,None]*(p+q)
        np.testing.assert_allclose((normal*q).sum(1),0.,atol=1.e-10)
        for key,v,n in [('mapped',speed(t+1,p),old),('moved',speed(t+1,q),normal),
                        ('turned',speed(t+1,q),new),('next_stage',speed(t,q),new)]:
            fields[key][pick] = (v*n).sum(1)
        # slab_supply.finish takes kinds 1 and 5 from the previous front.
        older = np.isin(d['source'][i],[1,5])
        fields['saved'][pick] = np.where(older,(speed(t+2,q)*new).sum(1),fields['turned'][pick])
    fields.update(local=1000*d['speed'][a],reference=1000*ref['speed'][b])
    stats = dict(raw=fields['local']-fields['reference'],ref_res=fields['mapped']-fields['reference'],
                 position=fields['moved']-fields['mapped'],direction=fields['turned']-fields['moved'],
                 local_res=fields['local']-fields['turned'],next_res=fields['local']-fields['next_stage'],
                 saved_res=fields['local']-fields['saved'])
    np.testing.assert_allclose(stats['ref_res']+stats['position']+stats['direction']+stats['local_res'],
                               stats['raw'],atol=1.e-10)
    tag = f'{lo}_{hi-1}'
    site, = [x for x in read(OUT/'matches.csv') if x['tag']==tag and x['over']=='301']
    pick, = np.flatnonzero(a==int(site['local_index']))
    assert b[pick]==int(site['ref_index'])
    for k in np.flatnonzero(abs(stats['saved_res'])>=.01):
        i = a[k]
        residuals.append(dict(index=i,t=d['burial'][i],confirmation=d['confirmation'][i],
                              source=d['source'][i],**{key:x[k] for key,x in fields.items()}))
    return dict(tag=tag,n=len(a),t=site['t'],source=d['source'][a[pick]],
                close=(abs(stats['saved_res'])<.01).sum(),**{k:x[pick] for k,x in fields.items()},
                **{k:np.average(abs(x),weights=d['mass'][a]) for k,x in stats.items()})


if __name__=='__main__':
    model,_ = reconstruction()
    d,ref = load('local'),data('earth')
    residuals = []
    save(OUT/'rates.csv',[rates(d,ref,model,lo,hi,residuals) for lo,hi in ((0,75),(75,100),(100,125))])
    if residuals:
        save(OUT/'residuals.csv',residuals)
