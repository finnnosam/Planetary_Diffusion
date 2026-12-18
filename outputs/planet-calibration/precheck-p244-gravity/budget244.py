"""Exact differences in residual power by harmonic, source and load layer."""
import csv
from itertools import islice
import numpy as np
from earth244 import OUT, PATHS, PREV, records, fields, kernels, metrics, prod, rms, geoids, L, R, compare_depth, save
from budget232 import sources, DEPTHS

OBS = dict(geoids())


def available():
    for name,path in PATHS.items():
        if (path/'loads.npz').is_file():
            with np.load(path/'loads.npz') as f:
                yield name,f['radii'],f['loads']


def transition(sheet):
    # Open flow has no sheet. Its correlation with measurements is undefined.
    with np.errstate(invalid='ignore' if not np.any(sheet) else 'raise'):
        return compare_depth(sheet)[0]


def gradients(a,b):
    return {k:(2*o-a-b)*((L>=2)&(L<=8))/prod(o,o) for k,o in OBS.items()}


def main():
    data, total, rows, changes = {}, [], [], []
    with (PREV/'gravity.csv').open() as f:
        prior = {r['run']:r for r in csv.DictReader(f)}
    for name,r,x in [*available(),*islice(sources(),2)]:
        for label,k in zip(('open','partial'),kernels(tuple(r))):
            n,h,s,p = fields(k,x)
            row = dict(run=name,interface=label,**metrics(n,h.sum(0)),**transition(s))
            total.append(row)
            print(name,label,*[round(row[i],4) for i in ('chambat_VR','nakiboglu_VR','chambat_ratio',
                                                         'chambat_correlation','rms','cap_km')])
            if name not in PATHS or label!='partial':
                continue
            key = {'control':'control','geometry':'history','continuity':'continuous'}.get(name)
            if key:
                for tag in OBS:
                    np.testing.assert_allclose(row[tag+'_VR'],float(prior[key][tag+'_VR']),atol=1e-10)
            mass = records(PATHS[name],[250])[0]['supplied']
            data[name] = n,p,mass,(R-r)/1000
    save(OUT/'responses.csv',total)
    for b,(nb,pb,mb,z) in data.items():
        for a in ('control','geometry','continuity') if b=='profile' else ('control','geometry'):
            if a==b or b=='control':
                continue
            na,pa,ma,za = data[a]
            np.testing.assert_array_equal(z,za)
            for tag,g in gradients(na,nb).items():
                def split(n):
                    return rms(n)/rms(OBS[tag]),prod(n,OBS[tag])/rms(n)/rms(OBS[tag])
                ra,ca = split(na)
                rb,cb = split(nb)
                delta = prod(nb-na,g)
                amp,align = (rb-ra)*(ca+cb-ra-rb),(cb-ca)*(ra+rb)
                supply = prod((mb-ma)*(na/ma+nb/mb)*.5,g)
                shape = prod((mb+ma)*(nb/mb-na/ma)*.5,g)
                np.testing.assert_allclose([amp+align,supply+shape],delta,atol=1.e-11)
                changes.append(dict(a=a,b=b,obs=tag,delta=delta,amplitude=amp,alignment=align,
                                    mass_a=ma,mass_b=mb,supply=supply,distribution=shape))
                pieces = []
                for depth,lo,hi in DEPTHS:
                    take = (z>=lo)&(z<hi)
                    for l in range(2,9):
                        parts = {k:prod((pb[k]-pa[k])[take].sum(0),g,l,l) for k in pa}
                        row = dict(a=a,b=b,obs=tag,depth=depth,degree=l,delta=sum(parts.values()),**parts)
                        rows.append(row)
                        if depth!='all':
                            pieces.append(row['delta'])
                np.testing.assert_allclose(sum(pieces),delta,atol=1.e-11)
                if tag=='chambat':
                    print(a,b,'change, amp, alignment, mass, distribution',np.round([delta,amp,align,supply,shape],4))
                    print(np.round(np.reshape(pieces,(-1,7)),3))
    save(OUT/'degrees.csv',rows)
    save(OUT/'changes.csv',changes)


if __name__=='__main__':
    main()
