"""Classify individual removals by activation and motion. Never join histories by address."""
import numpy as np
from trace241 import OUT, OUTPUTS, BASE, ROOT, regions, save, CubeSphere
from birth235 import previous, Links, find

KINDS = np.array(['initial','ridge','overlap','hole','fresh start','new ridge','unresolved'])


def lookup(keys, query):
    order = keys.argsort()
    i,ok = find(keys[order],query)
    return order[i],ok


def ancestry(start, live, n):
    """Walk backwards until the actual activation. A weld is not a new activation."""
    k = live[:,0].astype(int)
    active = np.arange(len(k))
    kind = np.zeros(len(k),int)
    date = np.full(len(k),250)
    moves = np.zeros(len(k),int)
    weld = np.zeros(len(k),bool)
    for t in range(start,250):
        with np.load(OUTPUTS/f'earth-inventory-236/edge-{t:03}.npz') as e, np.load(BASE/f'{t:03}.npz') as f:
            assert find(e['ocean'].cumsum(),k)[1].all(),t
            dst = e['dst']
            i,born = lookup(dst,k)
            add = active[born]
            date[add] = t
            kind[add] = np.array([2,1,3])[e['kind'][i[born]]]
            np.testing.assert_allclose(-live[add,1],e['birth'][i[born]],atol=.001,rtol=0)
            active = active[~born]
            k = k[~born]
            assert not np.isin(k,f['removed']).any()
            old = previous(k,f['moves'])
            moves[active] += old!=k
            flags = np.zeros(len(old),'u1')
            for j in reversed(range(int(f['count']))):
                Links(*(f[f'{j}_{name}'] for name in ('dst','src','flags'))).reverse(old,flags)
            weld[active] |= flags!=0
            k = old
    with np.load(ROOT/'initial.npz') as f:
        assert (f['owner'][k%n]==k//n).all()
        np.testing.assert_allclose(-live[active,1],250+f['ages'][k%n],atol=.001,rtol=0)
    return kind,date,moves,weld


def trace(g,arm,start,hi,lo,inventory):
    folder = OUT/f'{arm}-{start}'
    n = g.size
    with np.load(folder/f'{start}.npz') as f:
        live = f['live']
    if arm=='restart':
        kind,date,pre,weld = ancestry(start,live,n)
    else:
        kind,date,pre,weld = (np.full(len(live),x) for x in (4,start,0,False))
    for label in np.unique(kind):
        j = kind==label
        inventory.append(dict(start=start,arm=arm,origin=KINDS[label],sites=j.sum(),hidden=(live[j,2]>0).sum(),
                              nominal_km2=g.area[live[j,0].astype(int)%n].sum()/1e6,
                              moved=(pre[j]>0).sum(),weld=weld[j].sum()))
    origin = live[:,0].astype(int)
    moves = np.zeros(len(live),int)
    # Keep last burial cause only until resurfacing. -1 is inherited.
    cause = np.full(len(live),-1)
    data = []
    for t in range(start-1,lo-1,-1):
        with np.load(folder/f'{t}.npz') as f:
            key = live[:,0].astype(int)
            src,dst = f['moves'].T
            if len(src):
                i,ok = lookup(key,src)
                key[i[ok]] = dst[ok]
                moves[i[ok]] += 1
            addr = f['down']*n+f['site']
            i,ok = lookup(key,addr)
            # Welded columns may be transferred or hidden in the very same
            # step. Do not assign an ancestor across an unobserved weld.
            if not ok.all():
                assert t in (84,8)
                m = int((~ok).sum())
                i[~ok] = len(key)+np.arange(m)
                key = np.r_[key,addr[~ok]]
                live = np.vstack((live,np.column_stack((addr[~ok],f['born'][~ok],np.zeros((m,2))))))
                kind,date,origin,pre,weld,moves,cause = [
                    np.r_[x,np.full(m,v)] for x,v in zip((kind,date,origin,pre,weld,moves,cause),
                                                        (6,t,-1,0,True,0,-1))]
            np.testing.assert_array_equal(live[i,1],f['born'])
            fresh = f['fresh']
            co = np.isin(addr,f['zero'])
            assert (fresh[co] & (f['area'][co]==0)).all()
            cause[i[fresh]] = np.where(co[fresh],1,np.where(f['area'][fresh]==0,2,0))
            if t<=hi:
                j = f['gone']
                v = i[j]
                d = {k:f[k][j] for k in ('down','over','node','site','cell','born','area','entry','source')}
                ids = dict(f['ids'])
                for k in ('down','over'):
                    d[k+'_id'] = np.array([ids.get(a,-1) for a in d[k]])
                d.update(t=np.full(len(v),t),origin=origin[v],kind=kind[v],date=date[v],
                         pre=pre[v],weld=weld[v],moves=moves[v],cause=cause[v])
                data.append(d)
            nxt = f['live']
            ids = nxt[:,0].astype(int)
            z,old = lookup(key,ids)
            new = np.isin(ids,f['new'])
            assert not (old&new).any()
            assert not np.isin(ids,addr[f['gone']]).any()
            assert np.array_equal(live[z[old],1],nxt[old,1])
            live = nxt
            kind = np.where(old,kind[z],np.where(new,5,6))
            date = np.where(old,date[z],t)
            origin = np.where(old,origin[z],ids)
            pre = np.where(old,pre[z],0)
            weld = old&weld[z]
            moves = np.where(old,moves[z],0)
            cause = np.where(old&(live[:,2]>0),cause[z],-1)
    d = {k:np.concatenate([r[k] for r in data]) for k in data[0]}
    d.update(regions(g.xyz[d['node']]))
    np.savez(OUT/f'{arm}-{start}-removals.npz',**d)
    return d


def main():
    g = CubeSphere(217)
    inventory,rows = [],[]
    for start,hi,lo in ((100,84,76),(42,32,8)):
        for arm in ('restart','full'):
            d = trace(g,arm,start,hi,lo,inventory)
            for region in ('global','East Asia','Andes'):
                for code in [-1,*np.unique(d['kind'])]:
                    j = d[region] & ((code<0)|(d['kind']==code))
                    ok = j & (d['cell']>=0)
                    pos = ok & (d['area']>0)
                    a = d['area']/1e6
                    row = dict(start=start,arm=arm,region=region,origin='all' if code<0 else KINDS[code],
                               removed=j.sum(),matched=ok.sum(),positive=pos.sum(),zero=(j&(a==0)).sum(),
                               co=(j&(d['cause']==1)).sum(),unsupported=(j&(d['cause']==2)).sum(),
                               inherited=(j&(d['cause']==-1)).sum(),moved=(j&(d['moves']>0)).sum(),
                               aliased=(j&(d['down_id']==d['over_id'])).sum(),km2=a[j].sum(),accepted=a[ok].sum(),
                               moved_km2=a[pos&(d['moves']>0)].sum(),weld=(j&d['weld']).sum())
                    rows.append(row)
                    if code<0 or (region=='Andes' and start==42):
                        print(row['start'],arm,region,row['origin'],*[int(row[k]) for k in list(row)[4:]])
    save(OUT/'inventory.csv',inventory)
    save(OUT/'origins.csv',rows)


if __name__=='__main__':
    main()
