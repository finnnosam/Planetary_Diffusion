"""Write reproducible event chains and check the supported-contact experiment."""
from collections import Counter
from collision239 import read, layers, collision
from trace239 import OUT, ARMS, IDS, ss, CubeSphere, save, np
from compare235 import regions


def summary():
    a,b = [[r for r in read('lineage') if int(r['grid'])==p] for p in IDS]
    assert len(set(r['site'] for r in a))==len(a)==645 and len(b)==679
    assert Counter(r['origin'] for r in b)==dict(copy=635,hole=25,restart=19)
    f = {r['site']:r for r in read('front') if r['arm']=='footprint'}
    tests = read('lookup')
    swap = {}
    for r in tests:
        if int(r['swap_ok']):
            swap.setdefault(r['site'],r)
    recovered = {r['site'] for r in tests if int(r['new'])}
    supported = {i for i,r in swap.items() if int(r['override']) and int(r['support'])}
    result = []
    for r in a:
        i = r['site']
        x = f[i]
        assert (float(x['area'])==0)==(x['pair']=='5-5')
        result.append(dict(site=i,same=int(r['same']=='True'),km2=r['km2'],represented=x['area'],
                           exchange=int(i in swap),collision=int(i in supported),intermediate=x['middle'],
                           recovered=int(i in recovered)))
    save(OUT/'results.csv',result)
    for subset in [result,[r for r in result if float(r['represented'])>0],
                   [r for r in result if r['same'] and float(r['represented'])>0]]:
        print(len(subset),sum(float(r['represented']) for r in subset),
              [sum(int(r[k]) for r in subset) for k in ('exchange','collision','intermediate','recovered')],
              sum(float(r['represented']) for r in subset if r['recovered']))


def cases():
    g = CubeSphere(217)
    west = regions(g.xyz)['Andes']
    tracks,fronts = [],[]
    for t in range(42,21,-1):
        data = []
        for name in ARMS:
            root = OUT/'override' if t>=25 else OUT
            with np.load(root/name/f'{t}.npz') as f:
                d = dict(f)
            data.append(d)
            for p,j in ((59,147636),(5,247424),(42,244539),(5,243759),(59,142658),(59,142659),(5,245288)):
                if f'live{p}' not in d:
                    continue
                live = d[f'live{p}']
                c = live[live[:,0]==j]
                w = ss.nearest_nodes(g,g.xyz[[j]]@d[f'Q{p}'].T)[0]
                r = dict(arm=name,t=t,grid=p,site=j,node=w,live=len(c),born=c[0,1] if len(c) else '',
                         hidden=c[0,2] if len(c) else '',continental=c[0,3] if len(c) else '',
                         winner='',move_to='',fill_from='',gap='',gone='',trench='')
                if t<42:
                    r['winner'] = d['material_owner'][w]
                    m = d['moves']
                    v = m[(m[:,0]==p)&(m[:,1]==j)]
                    if len(v):
                        r['move_to'] = f'{v[0,2]}/{v[0,3]}'
                    a = d[f'fill{p}']
                    v = a[a[:,0]==j]
                    if len(v):
                        r.update(fill_from=v[0,2],gap=v[0,1])
                    i = np.flatnonzero((d['down']==p)&(d['site']==j))
                    if i.size:
                        r.update(gone=int(d['gone'][i[0]]),trench=d['cell'][i[0]])
                tracks.append(r)
        if not 25<=t<42:
            continue
        old,new = data
        edge = (old['owner']==5)&(old['b_other']==42)&old['trench']
        n = np.flatnonzero(west&edge&collision(new))
        n = n[layers(g,new,n)>0]
        np.testing.assert_allclose(old['Q42'],new['Q42'],atol=1.e-12)
        j = ss.nearest_nodes(g,g.xyz[n]@new['Q42'])
        for w,site in zip(n,j):
            fronts.append(dict(t=t,cell=w,site=site,old_speed=old['conv_rate'][w]*1000,
                               new_speed=new['conv_rate'][w]*1000))
    save(OUT/'examples.csv',tracks)
    # Count distinct grid 42 addresses. Each date is a separate diagnostic observation.
    for name in ARMS:
        events = {}
        for t in range(41,24,-1):
            with np.load(OUT/'override'/name/f'{t}.npz') as f:
                for a,i,b,j in f['moves']:
                    if a==42:
                        events[i] = (t,b)
                for r in fronts:
                    if r['t']==t:
                        r[name+'_last_move'],r[name+'_to'] = events.get(r['site'],('',''))
    print('edges',len(fronts),len({r['site'] for r in fronts}),Counter(r['direction_to'] for r in fronts))
    assert len({r['site'] for r in fronts if r['direction_to']==5 and r['footprint_to']==''})==61
    assert any(r['t']==26 and r['cell']==183763 and r['direction_last_move']==32
               and r['old_speed']==r['new_speed'] for r in fronts)
    save(OUT/'contacts.csv',fronts)


if __name__=='__main__':
    summary()
    cases()
