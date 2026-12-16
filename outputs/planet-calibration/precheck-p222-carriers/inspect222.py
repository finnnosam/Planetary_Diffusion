"""Attach stop causes and actual material decisions to strict pass 217 paths."""
import numpy as np

from audit222 import OUT, OLD, CACHE, sample, distance, save, grid, CubeSphere, nearest_nodes
from paths222 import paths, cohorts
from scripts.earth_event_paths import find, previous


def inputs(key,t):
    start = {'control':0,'p40':40,'p85':85}[key]
    if t<start:
        root,mode = OUT/str(start),'persist'
    else:
        root,mode = OUT/('85' if t<85 else '200'),'control'
    name = f'{t:03}.npz'
    return ((root/mode if t<85 else CACHE)/name, root/(mode+'-audit')/name)


def births(state,keys):
    cause = np.full(len(keys),'unknown',dtype='U28')
    gap = state['gap']
    idx,hit = find(gap,keys) if gap.size else (None,None)
    for name,flag in [('ocean gap',state['opened']&~state['land']),
                      ('continental gap',state['opened']&state['land']),
                      ('ocean grid fill',~state['opened'])]:
        if gap.size:
            cause[hit&flag[idx]] = name
    cause[np.isin(keys,state['hole'][0])] = 'hole copy'
    cause[np.isin(keys,state['arc'][:,0])] = 'backarc strip'
    assert (cause!='unknown').all()
    return cause


def measure(run,path,selected,g,xyz):
    n = selected.size
    keys = path['key'][:,selected]
    stop,reason = path['stop'][selected],path['reason'][selected]
    why = reason.copy()
    flags = ['owner','buried','cont']
    ints = ['host','target','attempt','moved'] + flags
    rows = {name:np.full((150,n),-1,np.int32) for name in ints}
    for t in range(150):
        f,b = inputs(run,t)
        with np.load(f) as source,np.load(b) as state:
            k = keys[t]
            en = source['entered'].cumsum()
            j,live = find(en,k)
            assert len(en)==len(state['labels'])
            if not t:
                empty = stop==0
                gap = np.unpackbits(state['new_world'])[nearest_nodes(g,xyz[selected[empty]])]
                why[empty] = np.where(gap,'modern gap','no modern reader')
            new = (stop==t+1)&(reason=='no input column')
            if new.any():
                assert not live[new].any()
                why[new] = births(state,k[new])
            ids = state['ids']
            slot = np.searchsorted(ids,k[live]//g.size)
            np.testing.assert_array_equal(ids[slot],k[live]//g.size)
            rows['host'][t,live] = state['hosts'][slot]
            rows['target'][t,live] = state['labels'][j[live]]
            for name in flags:
                rows[name][t,live] = np.unpackbits(state[name])[j[live]]
            old = previous(k[live],source['moves'])
            rows['moved'][t,live] = old!=k[live]
            who,what = state['attempt']
            if len(who):
                order = who.argsort()
                ix,found = find(who[order],old)
                code = np.where(found,what[order[ix]],0)
            else:
                code = np.zeros(len(old),int)
            np.testing.assert_array_equal(code==4,old!=k[live])
            rows['attempt'][t,live] = code
    assert not np.isin(why,['unknown','no input column','no live column']).any()
    return dict(site=selected+1,stop=stop,cause=why,**rows)


def first(mask):
    return np.where(mask.any(0),mask.argmax(0),-1)


def describe(run,summary,ids,db,da,cells,z,groups):
    code = summary['attempt']
    alive = (code>=0)
    wrong = alive&(summary['host']!=summary['target'])
    starts = first(wrong)
    full = first(code==2)
    cross = first(da>250)
    pair = first((da>250)&(db<=250))
    out = []
    for j,k in enumerate(ids):
        group = next(name for name,m in groups.items() if m[k])
        t = max(0,cross[j]-1)
        out.append(dict(site=k+1,group=group,lon=cells[k]%360-179.5,lat=89.5-cells[k]//360,
                        baseline_km=db[-1,j],trial_km=da[-1,j],modern_z=z[k],
                        stop=summary['stop'][j],cause=summary['cause'][j],
                        first_over250=cross[j],first_over_only_trial=pair[j],
                        host_at_cross=summary['host'][t,j] if cross[j]>0 else -1,
                        target_at_cross=summary['target'][t,j] if cross[j]>0 else -1,
                        first_wrong=starts[j],wrong=wrong[:,j].sum(),moves=(code[:,j]==4).sum(),
                        first_full=full[j],full=(code[:,j]==2).sum(),contested=(code[:,j]==3).sum(),
                        outside=(code[:,j]==1).sum(),buried=(summary['buried'][:,j]==1).sum(),
                        nonowner=(summary['owner'][:,j]==0).sum(),ocean=(summary['cont'][:,j]==0).sum()))
    save(OUT/(run+'-events.csv'),out)


def main():
    cells,xyz,tr,topo,use = sample()
    g = CubeSphere(217)
    all_paths = paths()
    err = {k:distance(v['pos'],topo['xyz'][:151]) for k,v in all_paths.items()}
    for arm in ['p40','p85']:
        sets = cohorts(err['control'][-1],err[arm][-1])
        ids = np.flatnonzero(np.logical_or.reduce(list(sets.values())))
        path,_ = inputs(arm,0)
        with np.load(path) as f:
            z = f['z'][nearest_nodes(g,xyz)]
        result = measure(arm,all_paths[arm],np.arange(len(cells)),g,xyz)
        np.savez_compressed(OUT/(arm+'-events.npz'),**result)
        paired = {k:v[...,ids] for k,v in result.items()}
        describe(arm,paired,ids,err['control'][:,ids],err[arm][:,ids],cells,z,sets)
    all_ids = np.arange(len(cells))
    result = measure('control',all_paths['control'],all_ids,g,xyz)
    np.savez_compressed(OUT/'control-events.npz',**result)


if __name__=='__main__':
    main()
