"""Cross how the slab samples motion with the circulation of later admissions."""
from itertools import product,combinations
import numpy as np
from run254 import OUT, read, save

CASES = tuple(''.join(x) for x in product('PT',repeat=3))


def history(path):
    return {int(r['t']):{k:float(v) for k,v in r.items()} for r in read(path/'track.csv')}


def summarize(path):
    h = history(path)
    motion = read(path/'motion.csv')
    last = {k:h[0][k] for k in ('depth','lat','lon','dlon','dlat','deep','base','smean2','s40rts')}
    for t in (125,75):
        for k in ('depth','lat','smean2','deep','base'):
            last[k+str(t)] = h[t][k]
    last['change'] = h[0]['depth']-h[75]['depth']
    last['peak'] = max(h,key=lambda t:h[t]['depth'])
    last['rebound'] = h[last['peak']]['depth']-h[0]['depth']
    last['late_change'] = h[0]['depth']-h[25]['depth']
    last['first1700'] = max((t for t in h if h[t]['depth']>=1700),default=-1)
    for axis,suffix in [('depth',''),('north','_n')]:
        rows = [r for r in motion if r['axis']==axis and int(r['t'])<75]
        assert len(rows)==75
        for k in ('delta','own','prior','later','pending','sheet','displacement','entry','diffusion','error'):
            last[k+suffix] = sum(float(r[k]) for r in rows)
        assert last['error'+suffix]<.001
    return last


def analyze(code,degree,keys):
    totals,effects,pairs = [],[],[]
    sampled,velocity,obs = {},{},{}
    for key in keys:
        path = OUT/f'{code}-{key}-{degree}-1'
        obs[key] = summarize(path)
        totals.append(dict(name=path.name,code=code,degree=degree,mode=key,**obs[key]))
        with np.load(path/'weights.npz') as f:
            sampled[key],velocity[key] = f['u'],f['v']
    # Each row uses the weights from one run, each column the later
    # velocity potential from another. Never advect an alternative label.
    u,v = np.stack(list(sampled.values())),np.stack(list(velocity.values()))
    values = np.einsum('itakl,jtkl->ija',u.conj(),v).real
    for i,key in enumerate(keys):
        np.testing.assert_allclose(values[i,i],[obs[key]['later'],obs[key]['later_n']],atol=1.e-6)
    for i,j in combinations(range(len(keys)),2):
        p,q = keys[i],keys[j]
        # Both paths from (i,i) to (j,j) receive equal weight.
        delta = values[j,j]-values[i,i]
        sample = (delta+values[j,i]-values[i,j])/2.
        flow = (delta-values[j,i]+values[i,j])/2.
        assert np.max(abs(delta-sample-flow))<1.e-9
        which = ''.join(str(k) for k in range(3) if p[k]!=q[k])
        pairs.append(dict(code=code,degree=degree,p=p,q=q,which=which,
                          depth=delta[0],sample=sample[0],flow=flow[0],north=delta[1],
                          sample_n=sample[1],flow_n=flow[1],change=obs[q]['change']-obs[p]['change'],
                          final=obs[q]['depth']-obs[p]['depth']))
    if len(keys)==8:
        for width in (1,2,3):
            for axes in combinations(range(3),width):
                # Difference of means, or repeated differences for interactions.
                weight = np.array([np.prod([1 if k[i]=='T' else -1 for i in axes]) for k in keys])
                effects.append(dict(code=code,degree=degree,axes=''.join(str(i) for i in axes),
                    **{name:weight@np.array([obs[k][name] for k in keys])/(2**(3-width))
                       for name in ('change','depth','rebound','later','sheet','prior','own','delta_n','lat','deep',
                                    'base','smean2','s40rts')}))
    return totals,effects,pairs


def main():
    results = [[],[],[]]
    for code in ('local','EEE'):
        for degree in (8,12):
            for rows,items in zip(results,analyze(code,degree,CASES),strict=True):
                rows.extend(items)
    for name,rows in zip(('paths','effects','pairs'),results,strict=True):
        save(OUT/(name+'.csv'),rows)


if __name__=='__main__':
    main()
