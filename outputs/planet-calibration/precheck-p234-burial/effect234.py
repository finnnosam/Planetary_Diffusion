"""Leverage on the present geoid of the isolated crossing cohort."""
import numpy as np
from trace234 import PRIOR, OUT, mf, save
from compare234 import ledger, trench, R
from match234 import nearest
from budget232 import kernels, metrics, fields, rms, prod
from source232 import responses, tomography


def build(d,e,age=False):
    x = {k:a[d['pulse']] for k,a in d.items()}
    r = mf.SlabRecord()
    r.z = x['depth']*1e3
    r.mass = nearest(x,e,False)['kg_ref'] if age else x['mass']
    r.pos = x['cross']
    radii = mf.load_radii(R,3e5)
    return r.layer_loads(3e5,len(radii),R,31,factor=mf.thermo_ratio((R-radii)/1000))


def main():
    d = ledger()
    e = trench()
    alt = ledger(OUT/'early',100,70)
    keep = ledger(OUT/'retain',100,70)
    with np.load(PRIOR/'control/000.npz') as f:
        r,loads = f['radii'],f['loads']
    k = kernels(tuple(r))[1]
    original = build(d,e)
    rows = []
    refs = {name:tomography(name,False)['middle'][1] for name in ('smean2','s40rts')}
    for name,u in [('control',original),('age',build(d,e,True)),('early',build(alt,e)),
                   ('retain',build(keep,e)),('E3',build(e,e)),('absent',0.*original)]:
        x = loads+(u-original)
        n,h,_,_ = fields(k,x)
        z = responses(r,x)['middle'][1]
        stats = metrics(n,h.sum(0))
        for ref,a in refs.items():
            stats[ref+'_deg4_error_m'] = rms(z-a,4,4)
            stats[ref+'_deg4_corr'] = prod(z,a,4,4)/rms(z,4,4)/rms(a,4,4)
        rows.append(dict(test=name,middle_m=rms(z,1,31),**stats))
    save(OUT/'effect.csv',rows)


if __name__=='__main__':
    main()
