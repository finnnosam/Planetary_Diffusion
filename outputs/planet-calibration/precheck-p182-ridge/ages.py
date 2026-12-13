"""Compare the two 250 Ma ocean interpretations in a common frame."""
import json
import numpy as np
import pygplates as pg
from scripts.earth_mantle import frame, sample, FILES
from ridge import OUT, LAST, START, CubeSphere
from measure import delivered, footprint


def compare(g):
    path = START/'control/initial.npz'
    model = pg.RotationModel(str(FILES/'optimisation/1000_0_rotfile_MantleOpt.rot'))
    rot,checks = frame(model,g,path)
    print(checks)
    assert checks['rotated_mask_pct']<checks['raw_mask_pct'] and max(checks['residual_deg'].values())<2
    second = sample(250,g.xyz@rot)
    with np.load(path) as f:
        old = f['ages']
        plate = f['ids'][f['owner']]
    with np.load(LAST/'forward/initial.npz') as f:
        added = np.isfinite(old) & np.isnan(f['ages'])
    area = g.area/1e6
    for k in [None,*np.unique(plate[added])]:
        p = added if k is None else added & (plate==k)
        print(k, 'added km2 / ambiguous km2 / median initial age',
              *np.round([area[p].sum(),area[p & np.isnan(second)].sum(),np.median(old[p])],1))
    np.savez_compressed(OUT/'age_check.npz',a=old,b=second,added=added,plate=plate)
    (OUT/'alignment.json').write_text(json.dumps(checks,indent=2))


def trace(g):
    with np.load(OUT/'age_check.npz') as f:
        old,new,plate,added = (f[k] for k in ('a','b','plate','added'))
    rows = delivered('forward',footprint(g)[1])
    for name,key in [('source',5),('destination',2)]:
        for k in np.unique(rows[:,key]):
            use = (rows[:,key]==k)&(rows[:,key+1]==2)
            if not use.any():
                continue
            sites = rows[use,key+2].astype(int)
            assert (added[sites] & (plate[sites]==k)).all()
            v = rows[use,-1]
            known = np.isfinite(new[sites])
            print(name,int(k), 'km3 / % corroborated / mean ages 2019 and 2022',
                  v.sum(),100*v[known].sum()/v.sum(),np.average(old[sites],weights=v),
                  np.average(new[sites[known]],weights=v[known]) if known.any() else None)


if __name__ == '__main__':
    g = CubeSphere(217)
    compare(g)
    trace(g)
