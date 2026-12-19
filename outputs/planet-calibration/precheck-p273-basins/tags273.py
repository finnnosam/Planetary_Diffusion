"""Replay existing cold and warm fields exactly, partitioning the thermal signal."""
from base273 import OUT, PREV, np, sys, save
from volume270 import (Cells, Events, Exchange, injection, supply, areas, check, transport,
                       DIP, R, UNIT, upper, diffuse)
from unittest.mock import patch
import volume270
import time

LABELS = ['older','far170','far100','farOther','other']


def distances(d,selected):
    from coverage269 import nearest, trench_geometry
    ref = trench_geometry()
    result = np.zeros(len(selected),int)
    for t in range(100,131):
        idx = np.flatnonzero(selected&(d['burial']==t))
        sites = np.flatnonzero((ref['donor']==902)&(ref['burial']==t))
        result[idx] = 3
        if len(idx) and len(sites):
            hit,km = nearest(d['pos'][idx],ref,sites)
            result[idx] = np.where(km>150,3,np.where(np.isfinite(ref['age'][hit]),1,2))
    return result


def run(code,n,split=False):
    start = time.monotonic()
    with np.load(PREV/'superbee'/f'{code}-exchange-{n}-52.npz') as f:
        expected = dict(f)
    g = Cells(n,52)
    d = supply(code,500)
    d['area'] = areas(code,d)
    e = Events(code,d)
    theta = 660.e3/np.tan(DIP)/R
    e.bins = g.bin(np.cos(theta)*d['pos']+np.sin(theta)*d['direction'])
    ex = Exchange(g)
    age = d['burial']
    far = (d['donor']==902)&(age<=250)
    group = np.select([age>250,far&(age>=170)&(age<=190),far&(age>=100)&(age<=130),far],
                      [0,1,2,3],default=4)
    names,begin = LABELS,250
    if split:
        group = distances(d,far)
        group[far&(age<100)] = 4
        names,begin = ['rest','known','missing','distant','recent'],130
    else:
        assert np.all(np.bincount(group)>0)
    cold,hot = np.zeros((2,*g.shape))
    tags = np.zeros((len(names),*g.shape))
    added,lost,erased = np.zeros((3,len(names)))
    x = np.zeros_like(expected['x'][0])
    log = []
    for t in range(499,-1,-1):
        vol,m = injection(g,e,t,1.)
        faces = g.flow(x)
        if vol.any():
            for f,v in zip(faces,ex.flux(vol)):
                f += v
        rate,defect = check(faces,g.volume,g.layer,vol)
        assert defect<1.e-10
        sub = max(1,int(np.ceil(rate/.45)))
        dt = 1./sub
        keep = (e.enter>=t)&(e.enter<t+1)
        idx = (group[keep],*(a[keep] for a in e.bins))
        inject = np.zeros((len(tags),*g.shape[1:]))
        np.add.at(inject,idx,d['mass'][keep])
        np.testing.assert_allclose(inject.sum(0),m,rtol=1.e-12)
        added += inject.sum((1,2))
        active = np.flatnonzero(added)
        if t>=begin:
            assert (active==0).all()  # no releases in the first transit years
        for _ in range(sub):
            if t<begin:
                for k in active:
                    lost[k] += transport(tags[k],g.volume,faces,dt,carrier=cold,scheme=2)[0]
                tags[:,g.layer] += inject*dt/g.volume[g.layer]
            flux = transport(cold,g.volume,faces,dt,scheme=2)[0]
            if t>=begin:
                lost[0] += flux
            transport(hot,g.volume,faces,dt,scheme=2)
            cold[g.layer] += m*dt/g.volume[g.layer]

        def traced(field,*args):
            if field is cold and t<begin:
                for k in active:
                    erased[k] -= diffuse(tags[k],*args)
            return diffuse(field,*args)

        with patch.object(volume270,'diffuse',traced):
            absorbed,_,_ = g.conduct(cold,hot)
        if t>=begin:
            erased[0] += absorbed
            tags[0] = cold
        assert tags.min()>=0
        retained = (tags*g.volume).sum((1,2,3))
        error = max(abs(retained+lost+erased-added)/np.maximum(UNIT,added))
        partition = np.max(abs(tags.sum(0)-cold))/max(1.,cold.max())
        assert max(partition,error)<1.e-10
        log.append(dict(t=t,error=error,partition=partition,defect=defect))
        x = g.loads(cold-hot)+upper(g,e,t)
        if t%5==0:
            np.testing.assert_array_equal(x,expected['x'][t//5])
        if t%50==0:
            print(code,n,t,round(time.monotonic()-start,1),flush=True)
    for field,ref in [(cold,'cold'),(hot,'hot')]:
        np.testing.assert_array_equal(field,expected[ref])
    loads = {key:g.loads(tag) for key,tag in zip(names,tags)}
    loads.update(warm=g.loads(-hot),upper=upper(g,e,0))
    np.testing.assert_allclose(sum(loads.values()),x,atol=1.e-6,rtol=1.e-10)
    prefix = f'{code}-{n}'
    if split:
        with np.load(OUT/f'{prefix}.npz') as f:
            np.testing.assert_allclose(loads['known']+loads['missing']+loads['distant'],
                                       f['far100'],atol=1.e-6,rtol=1.e-10)
        prefix += '-split'
    np.savez(OUT/f'{prefix}.npz',**loads)
    save(OUT/f'{prefix}-checks.csv',log)
    save(OUT/f'{prefix}-budget.csv',[dict(label=label,added=added[k]/UNIT,retained=retained[k]/UNIT,
            lost=lost[k]/UNIT,erased=erased[k]/UNIT) for k,label in enumerate(names)])


if __name__=='__main__':
    run(sys.argv[1],int(sys.argv[2]),'--split' in sys.argv)
