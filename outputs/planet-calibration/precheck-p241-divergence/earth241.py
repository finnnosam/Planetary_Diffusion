"""Compare contacts and lowlands at their own paleodates and positions."""
import numpy as np
from trace241 import OUT, OUTPUTS, BASE, FULL, ROOT, save, CubeSphere, regions
from compare234 import E3, coords, trench
from age235 import sample
from compare240 import nearest_nodes, SITES, masks, equirect_nodes, reduce_grid, grid, marine_surface
from measure import bins
from flux241 import records


def contacts(g):
    with np.load(E3/'trenches.npz') as f, np.load(E3/'ages.npz') as ages:
        tr = dict(f,age=ages['age_myr'])
    rows = []
    # Use all resolved subduction segments, without selecting on age or speed.
    for t in (63,29,231,230,228):
        with np.load(ROOT/f'stages/{t:03}.npz') as f:
            stage = f['owner']
            stage[np.isin(stage,f['missing'])] = -1
        q = np.flatnonzero(tr['t']==t)
        for arm in (('old','full') if t==63 else ('old','restart','full') if t==29 else ('full',)):
            if t>=228:
                nodes = np.array({231:[194154,194155],230:[194373],228:[194807]}[t])
                left = right = np.full(len(nodes),0. if t!=228 else 20/9)
                claims = np.full(len(nodes),-1)
            else:
                with np.load(OUT/arm/('contact-13.npz' if t==63 else 'contact-21.npz')) as f:
                    nodes,left,right,claims = (f[k] for k in ('nodes','left','right','claims'))
            xyz = g.xyz[nodes]
            lon,lat = coords(xyz)
            age = sample(np.full(len(nodes),t),lon,lat)
            r = q[(xyz@tr['xyz'][q].T).argmax(1)]
            km = np.arccos(np.clip((xyz*tr['xyz'][r]).sum(1),-1,1))*g.radius/1000
            # One Myr older in the same mantle frame. Proximity alone
            # cannot establish continuity of a particular arc segment.
            older = np.flatnonzero(tr['t']==t+1)
            prev = older[(xyz@tr['xyz'][older].T).argmax(1)]
            dist = np.arccos(np.clip((xyz*tr['xyz'][prev]).sum(1),-1,1))*g.radius/1000
            a = 2*np.sqrt(g.area.mean())/g.radius
            flanks = [stage[nearest_nodes(g,np.cos(a)*tr['xyz'][r]+s*np.sin(a)*tr['n_over'][r])]
                      for s in (-1,1)]
            for i,k in enumerate(r):
                rows.append(dict(t=t,arm=arm,node=nodes[i],lon=lon[i],lat=lat[i],left=left[i],right=right[i],
                                 claims=claims[i],local_age=age[i],plate=stage[nodes[i]],km=km[i],
                                 lower=tr['sub_pid'][k],upper=tr['over_pid'][k],speed=tr['conv_mm_yr'][k],
                                 incoming_age=tr['age'][k],side1=flanks[0][i],side2=flanks[1][i],
                                 prior_km=dist[i],prior_lower=tr['sub_pid'][prev[i]],
                                 prior_upper=tr['over_pid'][prev[i]],prior_speed=tr['conv_mm_yr'][prev[i]]))
            j = km<=150
            good = j&(tr['sub_pid'][r]==901)&(tr['over_pid'][r]==(301 if t==63 else 659))
            ok = good&(flanks[0]==901)&(flanks[1]==(301 if t==63 else 659))
            print(t,arm,len(nodes),j.sum(),good.sum(),ok.sum(),'mapped ages',age[np.isfinite(age)].size,
                  'distance',km.min(),km.max())
            if good.any():
                for k in ('conv_mm_yr','age'):
                    v = tr[k][r[good]]
                    print(k,np.nanmin(v),np.nanmax(v))
    save(OUT/'earth-contacts.csv',rows)


def supply():
    e = trench()
    rows = []
    for lo,hi in ((8,32),(76,84)):
        for reg,j in regions(e['pos']).items():
            use = j&(e['burial']>=lo)&(e['burial']<=hi)
            for a,b in [(-1,-1),(901,301),(901,659),(926,301),(926,601),(902,201),(911,201)]:
                k = use if a<0 else use&(e['donor']==a)&(e['host']==b)
                if k.any():
                    rows.append(dict(hi=hi,region=reg,lower=a,upper=b,area=e['area'][k].sum()/1e6,
                                     kg=e['mass'][k].sum(),age=np.average(e['age'][k],weights=e['area'][k])))
    save(OUT/'earth-entry.csv',rows)


def lowlands(g):
    with np.load(BASE.parent/'lagged-tracks.npz') as f, np.load(SITES/'sites.npz') as a:
        tr,sites = dict(f),dict(a)
    with np.load(OUTPUTS/'earth-sources-219/paired.npz') as f:
        i = sites['site']-1
        np.testing.assert_array_equal(f['cells'][i],sites['cells'])
        earth = f['z'][:,0,:9,:][:,:,i]
    np.testing.assert_array_equal(tr['site'],sites['site'])
    np.testing.assert_array_equal(earth[0,0],sites['height'])
    times = np.arange(0,41,5)
    log = records(FULL,[250])
    idx = equirect_nodes(g,720)
    model = np.full_like(earth,np.nan,dtype=float)
    valid = np.isfinite(earth).all((0,1))&(tr['key'][:41]>=0).all(0)
    for j,t in enumerate(times):
        with np.load(FULL/f'surface-{t}.npz') as f:
            raw = reduce_grid(f['raw'][idx],4).ravel()
        ix = bins(tr['pos'][t,valid]) if t else sites['cells'][valid]
        model[:,j,valid] = np.stack((raw,marine_surface(raw,grid(180))[0]))[:,ix]
    rows = []
    for reg,m in list(masks(sites).items())[:5]:
        j = valid&m
        def avg(x):
            return np.average(x[j],weights=sites['area'][j])
        for mode,obs,syn in zip(('raw','marine'),earth,model):
            for k,t in enumerate(times):
                rows.append(dict(t=t,region=reg,mode=mode,n=j.sum(),total=m.sum(),
                                 earth_m=avg(obs[k]),model_m=avg(syn[k]),sea=log[t]['sea'],
                                 earth_wet=100*avg(obs[k]<=0),model_wet=100*avg(syn[k]<=0)))
            print(reg,mode,j.sum(),m.sum(),round(avg(obs[0]-obs[-1]),1),round(avg(syn[0]-syn[-1]),1))
    save(OUT/'earth-lowlands.csv',rows)


if __name__=='__main__':
    g = CubeSphere(217)
    supply()
    lowlands(g)
    contacts(g)
