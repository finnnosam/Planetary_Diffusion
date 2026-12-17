"""Follow observed parent links. Quantities in km² except the loss ledger in SI."""
import sys
import numpy as np
from audit236 import BASE, ROOT, OLD, SOURCE, CELL, OUT, mf
from birth235 import previous, Links, find, CubeSphere, save, sources

# Formation date, age influence, initial cohort, all inherited, reset-on-copy date,
# then extensive areas for the same tags and all ocean including new ridges.
DATE,Q,SET,INIT,RESET,PRIOR,COPY,HOLE,VACANT,REST,A,B,C,T = range(14)


def split(state,area,index,dest_area):
    """Preserve extensive tags over an outgoing stencil including the original."""
    unique,inv = np.unique(index.ravel(),return_inverse=True)
    inv = inv.reshape(index.shape)
    demand = np.bincount(inv.ravel(),np.repeat(dest_area/index.shape[1],index.shape[1]))
    density = state[unique,A:]/(area[unique]+demand)[:,None]
    state[unique,A:] = density*area[unique,None]
    out = state[index].mean(1)
    out[:,A:] = density[inv].mean(1)*dest_area[:,None]
    return out


def transfer(k,x,frame,area):
    entered = frame['entered'].cumsum()
    old = previous(entered,frame['moves'])
    flags = np.zeros(len(old),'u1')
    count = int(frame['count'])
    for j in reversed(range(count)):
        Links(*(frame[f'{j}_{f}'] for f in ('dst','src','flags'))).reverse(old,flags)
    i,ok = find(k,old)
    u,ix = entered[ok],i[ok]
    y = x[ix]
    missing = np.ones(len(k),bool)
    missing[ix] = False
    if count:
        w = area(u)
        y[:,A:] *= (w/np.bincount(ix,w)[ix])[:,None]
    else:
        assert len(ix)==len(k) and not missing.any()
    return u,y,x[missing,A:].sum(0),int(((old[ok]!=u)&(y[:,Q]>0)).sum())


def thermal(age):
    return mf.thermal_mass_excess(age,3300,1030)


def align(keys,query):
    i,ok = find(keys,query)
    if not ok.all():
        raise ValueError((len(query),np.sum(~ok),query[~ok][:4]))
    return i


def track(stop):
    g = CubeSphere(217)
    n = g.size
    def area(addr):
        return g.area[addr%n]*1e-6
    with np.load(ROOT/'initial.npz') as f:
        age,owner = f['ages'],f['owner']
    k = np.sort((owner*n+np.arange(n))[np.isfinite(age)])
    origin = np.load(SOURCE/'provenance.npz')['origins']
    valid = abs(np.load(SOURCE/'audit.npz')['error'])<.001
    cohort = np.unique(origin[(origin[:,1]==250)&valid[origin[:,0].astype(int)],2].astype(int))
    x = np.zeros((len(k),T+1))
    x[:,DATE] = x[:,RESET] = (250+age[k%n]).astype('f4')
    x[:,Q] = k==CELL
    x[:,SET] = np.isin(k,cohort)
    x[:,PRIOR] = x[:,SET]*(x[:,DATE]-250)
    x[:,COPY:REST+1] = x[:,DATE,None]
    x[:,INIT] = 1
    x[:,A:C+1] = area(k)[:,None]*x[:,Q:INIT+1]
    x[:,T] = area(k)
    budget = x[:,A:].sum(0)
    assert budget[0]>0 and len(cohort)==196
    rows,losses,paths = [],[],[]
    for t in range(249,stop-1,-1):
        with np.load(OUT/f'edge-{t:03}.npz') as f:
            edge,dst,kind,birth,ocean = (f[z] for z in ('edge','dst','kind','birth','ocean'))
            live = ocean.cumsum()
            again = f['again']
        with np.load(BASE/f'{t:03}.npz') as f:
            en,y,discard,moved = transfer(k,x,f,area)
            rm = np.sort(f['removed'])
            vacated = np.isin(dst,f['moves'][0])
            reader = f['reader'].cumsum()
        # Recorded non-gap copies precede deletion. A hole can then read a new cell.
        add = np.zeros((len(dst),T+1))
        ridge = kind==1
        add[ridge,DATE] = t
        add[ridge,T] = area(dst[ridge])
        budget[T-A] += add[ridge,T].sum()
        copies = kind==0
        i = align(en,edge[copies])
        add[copies] = split(y,area(en),i,area(dst[copies]))
        hole = kind==2
        add[~hole,RESET] = t
        add[~hole,COPY] = t
        add[ridge|(copies&vacated),VACANT] = t
        add[ridge|(copies&~vacated),REST] = t
        add[ridge,HOLE] = t
        parent = edge[hole,0]
        old = find(en,parent)[1]
        existing = align(en,parent[old])
        assert not np.isin(parent[old],rm).any()
        add[np.flatnonzero(hole)[old]] = split(y,area(en),existing[:,None],area(dst[hole][old]))
        order = dst.argsort()
        fresh = order[align(dst[order],parent[~old])]
        assert not hole[fresh].any()
        add[np.flatnonzero(hole)[~old]] = split(add,area(dst),fresh[:,None],area(dst[hole][~old]))
        add[hole,RESET] = t
        add[hole,HOLE] = t
        err = abs(add[:,DATE]-birth).max(initial=0)
        assert err<.001,(t,err)
        add[:,DATE] = birth
        gone = np.zeros(len(y),bool)
        accepted = np.zeros(len(y),bool)
        path = OLD/f'loss-{t:03}.npz'
        if path.exists():
            with np.load(path) as f:
                idx = align(en,f['removed_down']*n+f['removed_site'])
                gone[idx] = True
                err = max(err,abs(y[idx,DATE]+f['removed_born']).max(initial=0))
                assert err<.001,(t,err)
                ids = align(en,f['down']*n+f['site'])
                accepted[ids] = True
                assert gone[ids].all()
                np.testing.assert_allclose(thermal(f['entry']-f['born'])*f['area'],f['mass'],rtol=1.e-10)
                losses.append(np.column_stack([np.full(len(ids),t),en[ids],-f['entry'],f['mass'],y[ids]]))
        rem = find(rm,en)[1] if len(rm) else np.zeros(len(en),bool)
        assert not (gone & ~rem).any()
        # Same-step reactivation uses a distinct record. Remove the predecessor first.
        idx,ok = find(en,live)
        present = ok & ~rem[idx]
        z = np.empty((len(live),x.shape[1]))
        z[present] = y[idx[present]]
        z[~present] = add[order[align(dst[order],live[~present])]]
        other = ~gone
        other[idx[present]] = False
        discard += y[other,A:].sum(0)+add[~find(live,dst)[1],A:].sum(0)
        used = y[gone,A:].sum(0)
        budget -= used+discard
        k,x = live,z
        np.testing.assert_allclose(x[:,A:].sum(0),budget,rtol=1.e-10,atol=1.e-4)
        direct = np.flatnonzero(k==CELL)
        mark = x[:,Q]>0
        paths.append(np.column_stack([np.full(mark.sum(),t),k[mark],x[mark,Q],x[mark,A]]))
        visible = np.flatnonzero(np.isin(reader,en[y[:,Q]>0]))
        read_area = float(area(visible)@y[align(en,reader[visible]),Q])
        def weighted(a,v):
            return float(area(a)@v)
        rows.append(dict(age=t,live=int((x[:,Q]>0).sum()),label=weighted(k,x[:,Q]),
                         finite=x[:,A].sum(),original=x[direct,A].sum(),moved=moved,
                         copies=weighted(dst[copies],add[copies,Q]),holes=weighted(dst[hole],add[hole,Q]),
                         vacated=weighted(dst[vacated],add[vacated,Q]),read_area=read_area,
                         lost=weighted(en[gone],y[gone,Q]),matched=weighted(en[accepted],y[accepted,Q]),
                         debited=used[0],deposited=y[accepted,A].sum(),other=discard[0],
                         reused=area(dst[again]).sum(),reactivated=weighted(dst[again],add[again,Q]),
                         max_error=err,all_area=area(k).sum(),all_finite=budget[-1],all_other=discard[-1],
                         all_lost=used[-1],all_matched=y[accepted,T].sum()))
        if t%10==0 or t==231:
            print(t,len(k),rows[-1]['live'],rows[-1]['label'],rows[-1]['finite'],flush=True)
    save(OUT/'inventory.csv',rows)
    np.save(OUT/'paths.npy',np.vstack(paths))
    if losses:
        np.save(OUT/'mass.npy',np.vstack(losses))


if __name__=='__main__':
    track(int(sys.argv[1]))
