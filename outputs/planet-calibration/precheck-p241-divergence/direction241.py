"""Check actual front labels at lookup, reconstructed IDs and independent flank samples."""
import numpy as np
from trace241 import OUT, ROOT, CubeSphere, save
from compare235 import trench
from planet_grid.fields import nearest_nodes


def assign(g, d, e, path):
    # Recover the actual motion pair from the front that supplied each deposit.
    # The material winner at confirmation may be a different plate.
    time = d['burial'].astype(int)+np.isin(d['source'],[1,5])
    result = {k:np.full(len(time),-1,int) for k in
              ('lower','upper','ref_lower','ref_upper','flank_lower','flank_upper','grid_a','grid_b','memory')}
    delta = 2*np.sqrt(g.area.mean())/g.radius
    for t in np.unique(time):
        with np.load(path/f'{t}.npz') as f:
            ids = dict(f['ids'])
            mem = {(a,b):w for a,b,w in f['polarity']}
            i = np.flatnonzero(time==t)
            fronts = np.vstack([f['visible'],f['covered']])
            assert len(np.unique(fronts[:,0]))==len(fronts)
            idx = np.argsort(fronts[:,0])
            cells,a,b = fronts[idx[np.searchsorted(fronts[idx,0],d['cell'][i])]].T
            np.testing.assert_array_equal(cells,d['cell'][i])
            assert (a!=b).all()
            result['grid_a'][i],result['grid_b'][i] = a,b
            result['memory'][i] = [mem.get(tuple(sorted((x,y))),-1) for x,y in zip(a,b)]
            for k,v in [('lower',a),('upper',b)]:
                result[k][i] = [ids.get(x,-1) for x in v]
    # Sample the rigid departure reconstruction at the entry date,
    # independently of the simulated trench and the supplied reference IDs.
    for t in np.unique(d['burial']):
        i = np.flatnonzero(d['burial']==t)
        k = np.flatnonzero(e['burial']==t)
        r = k[(d['pos'][i]@e['pos'][k].T).argmax(1)]
        np.testing.assert_array_equal(d['down_ref'][i],e['donor'][r])
        result['ref_lower'][i], result['ref_upper'][i] = e['donor'][r],e['host'][r]
        with np.load(ROOT/f'stages/{int(t):03}.npz') as f:
            labels = f['owner']
            missing = f['missing']
        for name,sign in [('flank_lower',-1),('flank_upper',1)]:
            p = np.cos(delta)*e['pos'][r]+sign*np.sin(delta)*e['direction'][r]
            v = labels[nearest_nodes(g,p)]
            result[name][i] = np.where((v<0)|np.isin(v,missing),-1,v)
    d.update(result)
    for k in ('ref','flank'):
        a,b = d[k+'_lower'],d[k+'_upper']
        valid = (a>=0)&(b>=0)&(a!=b)
        d[k+'_reverse'] = valid&(a==d['upper'])&(b==d['lower'])
        d[k+'_same'] = valid&(a==d['lower'])&(b==d['upper'])
    d['changed'] = (d['lower']!=d['donor'])|(d['upper']!=d['host'])


def summarize(d,j):
    m = d['mass']
    opp = j & d['opposed']
    near = opp & (d['km']<=150)
    direct = near & d['ref_reverse']
    flank = near & d['flank_reverse']
    return dict(kg=m[j].sum(),bad=m[opp].sum(),near=m[near].sum(),direct=m[direct].sum(),
                flank=m[flank].sum(),both=m[flank&direct].sum(),either=m[flank|direct].sum(),
                conflict=m[near&(d['ref_same']|d['flank_same'])].sum(),changed=m[j&d['changed']].sum(),
                memory=m[near&(d['memory']==d['grid_b'])].sum(),
                covered=m[opp&(d['source']>=5)].sum())


def main():
    g,e = CubeSphere(217),trench()
    rows,groups = [],[]
    for start in (100,42):
        for arm in ('restart','full'):
            path = OUT/f'{arm}-{start}'
            with np.load(OUT/f'{path.name}-flux.npz') as f:
                d = dict(f)
            assign(g,d,e,path)
            np.savez(OUT/f'{path.name}-direction.npz',**d)
            for region in ('global','East Asia','Andes'):
                j = d[region]
                row = dict(start=start,arm=arm,region=region,**summarize(d,j))
                rows.append(row)
                print(start,arm,region,*[round(v/1e18,3) for v in list(row.values())[3:]])
                pairs = np.unique(np.column_stack((d['lower'][j],d['upper'][j])),axis=0)
                for a,b in pairs:
                    mask = j&(d['lower']==a)&(d['upper']==b)
                    groups.append(dict(start=start,arm=arm,region=region,lower=a,upper=b,**summarize(d,mask)))
    save(OUT/'geometry.csv',rows)
    save(OUT/'pairs.csv',groups)


if __name__=='__main__':
    main()
