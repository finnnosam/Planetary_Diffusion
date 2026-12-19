"""Separate reconstructed trench geometry from its age-supported heat supply."""
from base269 import inputs,np,save,OUT,sys
from compare234 import trench,trench_geometry,E3,coords
from planet_tectonics.contacts import closest
from planet_grid.fields import nearest_nodes
from earth244 import ROOT,CubeSphere
from audit259 import DATA
sys.path.insert(0,str(E3))
from sample_ages import read_grid,sample


def offset(p,n,a):
    a = np.deg2rad(a)
    return p*np.cos(a)+n*np.sin(a)


def nearest(p,e,idx):
    j,d = closest(p,e['pos'][idx])
    return idx[j],12742*np.arcsin(d/2)


def inspect(t,donor,host,d,e,g,tables):
    pair = lambda a:(a['donor']==donor)&(a['host']==host)
    use = np.flatnonzero(pair(d)&(d['burial']==t))
    p = d['pos'][use]
    ref = np.flatnonzero(e['burial']==t)
    sites = ref[pair(e)[ref]]
    known = np.isfinite(e['age'])
    meta = dict(t=t,donor=donor,host=host)
    if not len(use) or not len(ref) or not known[ref].any():
        tables['coverage'].append(dict(**meta,local=len(use),geometry=len(sites),thermal=known[sites].sum(),
            median='',maximum='',oldMedian='',oldMax='',normal='',opposed='',km2=d['area'][use].sum()/1.e6))
        return
    idx,dist = nearest(p,e,ref)
    _,old = nearest(p,e,ref[known[ref]])
    _,rev = closest(e['pos'][sites],p)
    nv = (d['direction'][use]*e['direction'][idx]).sum(1)
    for flag in (True,False):
        hit = known[sites]==flag
        if not hit.any():
            continue
        j = sites[hit]
        area = e['area'][j]/1.e6
        tables['reverse'].append(dict(**meta,known=flag,samples=len(j),area=area.sum(),
            speed=np.average(e['speed'][j],weights=area)*1000,
            median=np.median(12742*np.arcsin(rev[hit]/2)),maximum=12742*np.arcsin(rev[hit].max()/2)))
    tables['coverage'].append(dict(**meta,local=len(use),geometry=len(sites),thermal=known[sites].sum(),
        median=np.median(dist),maximum=dist.max(),oldMedian=np.median(old),oldMax=old.max(),
        normal=np.median(nv),opposed=(nv<0).sum(),km2=d['area'][use].sum()/1.e6))
    # At each reconstructed site count the reconstructed area only once.
    # The local mass retains its original attribution, even at a junction.
    with np.load(ROOT/f'stages/{t:03}.npz') as f:
        owner = f['owner']
    over = owner[nearest_nodes(g,offset(e['pos'][idx],e['direction'][idx],1.))]
    sub = owner[nearest_nodes(g,offset(e['pos'][idx],e['direction'][idx],-1.))]
    group = np.column_stack([e['donor'][idx],e['host'][idx],known[idx]])
    for a,b,flag in np.unique(group,axis=0):
        take = (group==[a,b,flag]).all(1)
        j,u = idx[take],use[take]
        w = d['area'][u]
        def avg(v):
            return np.average(v,weights=w)
        tables['matched'].append(dict(**meta,slab=a,over=b,known=bool(flag),n=len(u),
            km2=w.sum()/1.e6,uniqueArea=e['area'][np.unique(j)].sum()/1.e6,kg=d['mass'][u].sum(),
            floor=avg(d['age'][u]),speed=avg(d['speed'][u])*1000,refSpeed=avg(e['speed'][j])*1000,
            dot=avg(nv[take]),sameSub=(sub[take]==a).sum(),sameOver=(over[take]==b).sum(),
            network=(over[take]==-1).sum(),localHost=(over[take]==host).sum()))
    # Does the age of the previous front (kinds 1 and 5) explain adjoining IDs?
    prev = np.isin(d['source'][use],[1,5])
    if prev.any() and (e['burial']==t+1).any():
        earlier = np.flatnonzero(e['burial']==t+1)
        jj,sep = nearest(p[prev],e,earlier)
        tables['previous'].append(dict(**meta,n=prev.sum(),same=pair(e)[idx[prev]].sum(),
            earlier=pair(e)[jj].sum(),median=np.median(sep),maximum=sep.max()))
    # Verify the archived sampler on the source grid, then probe further
    # seaward only for diagnosis. Do not fill missing ages from remote sites.
    if (~known[sites]).any():
        grid = read_grid(next(DATA.glob(f'Muller2019/**/*AgeGrid-{t}.nc')))
        f = np.full(len(sites),np.nan)
        for deg in (.5,1.,1.5,2.,3.,5.,10.):
            q = offset(e['pos'][sites],e['direction'][sites],-deg)
            age = sample(*coords(q),*grid)
            fresh = np.isnan(f)&np.isfinite(age)
            f[fresh] = age[fresh]
            if deg==1.5:
                np.testing.assert_allclose(f,e['age'][sites],rtol=1.e-6,equal_nan=True)
            who = owner[nearest_nodes(g,q)]
            tables['offsets'].append(dict(**meta,deg=deg,first=fresh.sum(),missing=np.isnan(f).sum(),
                 stillDonor=(np.isnan(f)&(who==donor)).sum(),network=(np.isnan(f)&(who==-1)).sum()))


def main():
    e = trench_geometry()
    known = np.isfinite(e['age'])
    d = inputs('local')
    cached = inputs('earth')
    live = trench()
    for k,v in cached.items():
        np.testing.assert_array_equal(live[k],v)
    print('all ages',len(known),known.sum(),e['area'][known].sum()/e['area'].sum())
    g = CubeSphere(217)
    tables = {k:[] for k in ('coverage','reverse','matched','previous','offsets')}
    for args in [(220,505,301),(210,505,301),(170,530,301),(170,902,101),(80,53401,529),(15,911,201)]:
        inspect(*args,d,e,g,tables)
    for name,rows in tables.items():
        save(OUT/(name+'.csv'),rows)


if __name__=='__main__':
    main()
