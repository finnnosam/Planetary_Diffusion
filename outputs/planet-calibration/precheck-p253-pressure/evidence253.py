"""Source matches and an exact decomposition of the Izanagi projection change."""
import numpy as np
from pressure253 import OUT, save, read
from track253 import masks, centroid
from path250 import nearest, select, data


def source(code):
    ref = data('earth')
    with np.load(OUT/f'{code}-partial-8-1'/'trench.npz') as f:
        d = dict(f)
    with np.load(OUT/f'{code}-pressure-8-1'/'trench.npz') as f:
        change = f['ans'][:,1]-d['ans'][:,1]
    for host in [380,505,602]:
        pair = 926,host
        a = np.flatnonzero(masks(d)['group']&select(d,pair))
        e,km = nearest(dict(pos=d['pos'][a]),ref,d['burial'][a],select(ref,pair))
        matched = km<=150
        i = a[matched]
        j = e[matched]
        assert matched.any() and np.all(ref['burial'][j]==d['burial'][i])
        m = d['mass'][i]

        def avg(x):
            return np.average(x,weights=m)

        u = change[i].argmin()
        p,q = i[u],j[u]
        lon,lat = centroid(d['pos'][p])
        yield dict(code=code,host=host,count=len(a),matched=len(i),share=m.sum()/d['mass'][a].sum(),
                   km=avg(km[matched]),age=avg(d['age'][i]),ref_age=avg(ref['age'][j]),
                   speed=avg(d['speed'][i])*1000,ref_speed=avg(ref['speed'][j])*1000,
                   impact=change[a].sum(),matched_impact=change[i].sum(),t=d['burial'][p],lon=lon,lat=lat,
                   sample_km=km[matched][u],sample_age=d['age'][p],sample_ref_age=ref['age'][q],
                   sample_speed=d['speed'][p]*1000,sample_ref_speed=ref['speed'][q]*1000)


def field(code,mode,degree,group):
    d = read(OUT/f'{code}-{mode}-{degree}-1'/'track.csv')
    return {int(r['t']):{k:float(v) for k,v in r.items() if k!='group'} for r in d if r['group']==group}


def changes(code,degree,group):
    a,b = (field(code,m,degree,group) for m in ('partial','pressure'))
    np.testing.assert_array_equal(list(a),list(b))
    np.testing.assert_allclose([r['paid'] for r in a.values()],[r['paid'] for r in b.values()])
    p,q = a[0],b[0]
    common = (p['gain']+q['gain'])/2.
    for model,label in [('smean2','u'),('s40rts','v')]:
        # At one common radial gain, write the projected geographic signal
        # as mass times mean angular weight. Split its change symmetrically.
        up,uq = p[label]/p['deep'],q[label]/q['deep']
        mass = common*(up+uq)/2.*(q['deep']-p['deep'])
        horizontal = common*(q['deep']+p['deep'])/2.*(uq-up)
        radial = (q[model]-common*q[label])-(p[model]-common*p[label])
        delta = q[model]-p[model]
        np.testing.assert_allclose(mass+horizontal+radial,delta,atol=1.e-13)
        yield dict(code=code,degree=degree,group=group,model=model,before=p[model],after=q[model],
                   delta=delta,mass=mass,horizontal=horizontal,radial=radial,
                   lon0=p['dlon'],lat0=p['dlat'],lon1=q['dlon'],lat1=q['dlat'],
                   base0=p['base']/p['paid'],base1=q['base']/q['paid'],
                   deep0=p['deep']/p['paid'],deep1=q['deep']/q['paid'])


def main():
    codes = ('local','EEE')
    save(OUT/'match.csv',[r for code in codes for r in source(code)])
    save(OUT/'factors.csv',[r for code in codes for deg in [8,12] for group in ['single','group']
                          for r in changes(code,deg,group)])


if __name__=='__main__':
    main()
