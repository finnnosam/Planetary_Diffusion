"""Cross endpoint depth and angular position on the identical set of tracers."""
import numpy as np
from run258 import OUT,save,CODES,dest
from arrivals257 import atlas
from track258 import NAMES


def fetch(path):
    with np.load(path/'paths.npz') as f:
        m = dict(f)
    m['deep'] = (m['depth']>=1700)&(m['depth']<2500)
    m['region'] = atlas(m['pos'])
    m['atl'] = m['region']==23
    m['west'] = np.isin(m['region'],[22,28])
    assert m['err']<1.e-6
    return m


def cross(code,n,key,a,b):
    for k in ('ev','w','start','initial'):
        np.testing.assert_array_equal(a[k],b[k])
    both = a['live']&b['live']
    w = a['w']
    meta = dict(code=code,n=n,key=key)
    def mass(mask):
        return w[mask].sum()/1.e19
    # Attribute cross-terms equally to the change in depth and angle.
    row = dict(**meta,live=w[both].sum()/w.sum(),err=float(b['err']))
    for k in ('atl','west'):
        u,v = [m['deep']&both for m in (a,b)]
        x,y = a[k],b[k]
        initial,final = mass(u&x),mass(v&y)
        angle = .5*(mass(u&y)-initial+final-mass(v&x))
        depth = .5*(mass(v&x)-initial+final-mass(u&y))
        assert abs(angle+depth-final+initial)<1.e-10
        for bound in (1700,2500):
            old,new = [(m['depth']>=bound)&both for m in (a,b)]
            row[f'{k}_below{bound}'] = .5*sum(mass(new&j)-mass(old&j) for j in (x,y))
        assert abs(depth-row[k+'_below1700']+row[k+'_below2500'])<1.e-10
        row.update({k+'_start':initial,k+'_end':final,k+'_angle':angle,k+'_depth':depth,
                    k+'_same':mass(u&v&x&y),k+'_gain':mass(v&y&~(u&x)),k+'_loss':mass(u&x&~(v&y))})
    return row


def paths(code,n,key,a,b):
    both = a['live']&b['live']
    w = a['w']
    for label,m in [('all',both),('original',both&a['deep']&a['atl']),
                    ('current',both&b['deep']&b['atl']),('west',both&b['deep']&b['west'])]:
        if not m.any():
            continue
        def avg(v):
            return np.average(v[m],axis=0,weights=w[m])
        mean = avg(b['legs'])
        old = avg(a['legs'])
        yield dict(code=code,n=n,key=key,group=label,mass=w[m].sum()/1.e19,depth=avg(b['depth']),
                   before=old.sum(),east=mean.sum(),delta=mean.sum()-old.sum(),
                   shallow=mean[0].sum(),mid=mean[1].sum(),deep=mean[2:].sum(),
                   **dict(zip(NAMES,mean.sum(0),strict=True)),
                   **dict(zip(['change_'+k for k in NAMES],(mean-old).sum(0),strict=True)))


def main():
    rows,changes = [],[]
    for code in CODES:
        for n in (48,64):
            a = fetch(dest(code,n,'P'))
            for f in sorted(OUT.glob(f'{code}-{n}-*/paths.npz')):
                b = fetch(f.parent)
                key = f.parent.name.split('-')[-1]
                changes.append(cross(code,n,key,a,b))
                rows.extend(paths(code,n,key,a,b))
    save(OUT/'cross.csv',changes)
    save(OUT/'paths.csv',rows)


if __name__=='__main__':
    main()
