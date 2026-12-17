"""Propagate the observed age donors forward and verify the reverse weights and reads."""
import numpy as np
from birth235 import OUT, BASE, CubeSphere, sources, save
from scripts.earth_event_paths import previous
from links import Links


def main():
    d = sources()
    g = CubeSphere(217)
    with np.load(OUT/'provenance.npz') as f:
        origins,steps,tracks = f['origins'],f['steps'],f['tracks']
    a,t,b,w,c,lon,lat = origins.T
    i = a.astype(int)
    ok = abs(np.bincount(i,w*c)+d['born'])<.001
    keys = b[(t==250)&ok[i]].astype(int)
    seeds,index = np.unique(keys,return_inverse=True)
    share = np.bincount(index,weights=(w*d['area'][i])[(t==250)&ok[i]])
    area = g.area[seeds%g.size]
    rank = np.argsort(-share/area)
    best = seeds[rank[0]]
    save(OUT/'donors.csv',[dict(address=seeds[j],km2=area[j]/1.e6,contribution=share[j]/1.e6,
                               ratio=share[j]/area[j]) for j in rank])
    a0 = np.bincount(i,w*(t==250))
    a1 = np.bincount(i,w*(t==250)*(b==best))
    # Address table is overwritten whenever an index is reactivated. Only dereference
    # addresses on the predecessor graph. Rows carry formation date and two tracers.
    size = int(max(steps[:,3].max(),steps[:,4].max(),tracks[:,2].max(),
                   np.max(d['down']*g.size+d['site'])))+g.size
    table = np.zeros((size,3),np.float64)
    stamps = np.zeros(size,np.int16)
    timeline = []
    age_along = np.empty(len(tracks))
    checked = np.zeros(len(ok),bool)
    last = np.zeros(0,int)
    # Only addresses needed by some final loss are present in this forward reduction.
    # Recover the intermediate active set from the same inverse graph.
    states = {}
    target = (d['down']*g.size+d['site']).astype(int)
    for age in range(int(d['confirmation'].min()),250):
        with np.load(BASE/f'{age:03}.npz') as f:
            live = last
            new = target[d['confirmation']==age]
            step = steps[steps[:,1]==age]
            holes = step[step[:,5]==1,3:5].astype(int)
            overlap = step[step[:,5]==0,3:5].astype(int).reshape(-1,9,2)
            hole = np.unique(holes,axis=0)
            mix = np.unique(overlap.reshape(-1,18),axis=0).reshape(-1,9,2)
            born = np.unique(b[t==age].astype(int))
            cut = np.r_[hole[:,0],mix[:,0,0],born]
            entered = np.unique(np.r_[np.setdiff1d(np.r_[live,hole[:,1]],cut),new,mix[:,:,1].ravel()])
            old = previous(entered,f['moves'])
            flags = np.zeros(len(old),'u1')
            for j in reversed(range(int(f['count']))):
                Links(*(f[f'{j}_{k}'] for k in ('dst','src','flags'))).reverse(old,flags)
            states[age] = live,new,entered,old,hole,mix,born
            last = np.unique(old)
    initial = t==250
    k = b[initial].astype(int)
    table[k,0] = c[initial].astype('f4')
    table[k,1] = 1
    table[k,2] = k==best
    stamps[k] = 250
    for age in range(250,min(states)-1,-1):
        counts = dict(blend=0,hole=0,transfer=0)
        if age==250:
            live = last
        else:
            live,new,entered,old,hole,mix,born = states[age]
            assert (stamps[old]==age+1).all(),age
            table[entered] = table[old]
            counts['transfer'] = int(((entered!=old)&(table[entered,2]>0)).sum())
            j = d['confirmation']==age
            checked[j] = True
            got = table[new]
            np.testing.assert_allclose(got[:,1],a0[j],atol=1.e-8)
            np.testing.assert_allclose(got[:,2],a1[j],atol=1.e-8)
            np.testing.assert_allclose(got[ok[j],0],-d['born'][j&ok],rtol=0,atol=.001)
            table[born] = [age,0,0]
            dst = mix[:,0,0]
            table[dst] = table[mix[:,:,1]].mean(1)
            table[dst,0] = table[dst,0].astype('f4')
            counts['blend'] = int((table[dst,2]>0).sum())
            table[hole[:,0]] = table[hole[:,1]]
            counts['hole'] = int((table[hole[:,0],2]>0).sum())
            stamps[live] = age
        use = tracks[:,0]==age
        address = tracks[use,2].astype(int)
        assert (stamps[address]==age).all()
        age_along[use] = table[address,0]-age
        active = table[live,2]>0
        timeline.append(dict(age=age,active=active.sum(),area=(g.area[live%g.size]@table[live,2])/1e6,
                             **counts))
    assert checked.all()
    np.save(OUT/'along.npy',age_along)
    save(OUT/'propagation.csv',timeline)


if __name__=='__main__':
    main()
