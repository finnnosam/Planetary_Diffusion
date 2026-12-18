"""Reconcile all three readings of the same deep response."""
import numpy as np
from pressure253 import OUT, read, save, checks


def main():
    checks()
    codes = ['local','EEE','whole']
    cases = {f'{code}-{mode}-{deg}-1' for code in codes for deg in [8,12]
             for mode in (['pressure','partial','spread','contrast','normal'] if deg==8
                          else ['pressure','partial'])}
    traced = {n for n in cases if n.split('-')[1] in ['partial','pressure','spread']}
    tracked = {n for n in traced if not n.startswith('whole') and 'spread' not in n}
    totals = {r['name']:r for r in read(OUT/'net.csv')}
    assert cases=={r['name'] for r in read(OUT/'summary.csv')}=={r['name'] for r in read(OUT/'results.csv')}
    assert traced==set(totals)
    assert len(read(OUT/'seismic.csv'))==24*len(cases)
    assert len(read(OUT/'factors.csv'))==16
    sources,targets = {},{}
    maxerr = reverse = 0.
    moving = []
    for name in sorted(cases):
        dest = OUT/name
        code = name.split('-')[0]
        rows = read(dest/'checks.csv')
        assert len(rows)==250
        maxerr = max(maxerr,max(float(r[k]) for r in rows for k in ['thermal','tracer','volume']))
        q = [[float(r[k]) for k in ['area','paid']] for r in rows]
        np.testing.assert_allclose(q,sources.setdefault(code,q),rtol=1.e-12)
        w = [[float(r[k]) for k in ['t','admitted']] for r in read(dest/'steps.csv')]
        np.testing.assert_allclose(w,targets.setdefault(code,w),rtol=1.e-12)
        if name in traced:
            with np.load(dest/'trench.npz') as f:
                reverse = max(reverse,np.max(f['residual']))
            for model in ('smean2','s40rts'):
                row, = [r for r in read(OUT/'seismic.csv') if r['name']==name and r['model']==model
                        and r['kind']=='signed' and r['top']=='1700' and r['hi']=='4']
                np.testing.assert_allclose(float(totals[name][model]),float(row['ratio'])*float(row['corr']),
                                           atol=1.e-10,rtol=1.e-9)
        if name in tracked:
            rows = read(dest/'motion.csv')
            assert len(rows)==250 and max(float(r['err']) for r in read(dest/'track.csv'))<1.e-10
            for axis in ('depth','north'):
                for start,end in [(125,75),(75,0),(125,0)]:
                    a = [r for r in rows if r['axis']==axis and end<=int(r['t'])<start]
                    assert len(a)==start-end
                    sums = {k:sum(float(r[k]) for r in a) for k in rows[0] if k not in ('t','axis')}
                    assert sums['error']<.001
                    moving.append(dict(name=name,axis=axis,start=start,end=end,**sums))
    assert maxerr<1.e-10 and reverse<1.e-9
    save(OUT/'movement.csv',moving)
    print(len(cases),len(traced),len(tracked),'closure',maxerr,reverse,max(v['error'] for v in moving))


if __name__=='__main__':
    main()
