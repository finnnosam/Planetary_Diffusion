"""Endpoint and thin-layer tests on common density fields."""
import sys
import numpy as np
from run258 import OUT,dest,base,L,R,CODES,save
from lid258 import Lid,D
from motion258 import UNIT
from profiles247 import score,rms,prod


def check(g,lid,small):
    if not small:
        return
    near = Lid(g,lid.mode,depth=1.e-3)
    bare = Lid(g,lid.mode,depth=0.)
    for k in ('f','end','tor'):
        v,w = getattr(near,k),getattr(bare,k)
        err = abs(v-w).max()/abs(w).max()
        print(k,'limit error',err,flush=True)
        assert err<1.e-6


def evaluate(g,lid,code,n,key):
    with np.load(dest(code,n,key)/'result.npz') as f:
        x,t = f['x'],f['T'][2]
        y0 = f['T' if lid.pressure else 'P']
        previous = f[lid.mode] if lid.mode in f else None
    v = lid.velocity(1)[0]
    free = lid.background(x,t,D)
    y = lid.endpoint(x,v,t)
    if previous is not None:
        np.testing.assert_allclose(y,previous,rtol=1.e-9,atol=1.e-7)
    np.testing.assert_allclose(lid.endpoint(x,free[1],t),y0,rtol=1.e-10,atol=1.e-7)
    # Positive radial velocity is outward. The angular rate of the
    # imposed tangential motion is common to both radii.
    actual = free[0]+lid.radial[D]*(v-free[1])
    thin = -(R-lid.radius)/lid.radius*D*(D+1)*v
    if lid.radius==R:
        assert not actual.any()
    else:
        assert prod(actual,thin,1,24)>0
    fixed = lid.endpoint(x,v*0,t)
    moving = y-fixed
    return dict(code=code,n=n,key=key,lid=lid.mode,
                radial=UNIT*rms(actual,1,24),estimate=UNIT*rms(thin,1,24),
                mismatch=UNIT*rms(actual-thin,1,24),fixed_geoid=rms(fixed[0]),
                velocity_geoid=rms(moving[0]),fixed_relief=rms(fixed[1],1,31),
                velocity_relief=rms(moving[1],1,31),**score(y))


def main(quick):
    g = base.Thermal(48,1,L)
    rows = []
    for name in ('buriedP','full','buriedT','dynamic'):
        lid = Lid(g,name)
        check(g,lid,quick and name.startswith('buried'))
        for code in CODES:
            for key in (['P','T'] if quick else ['P','T','full','dynamic','buriedP','buriedT']):
                rows.append(evaluate(g,lid,code,48,key))
        print(name,flush=True)
    save(OUT/('frozen.csv' if quick else 'matrix.csv'),rows)


if __name__=='__main__':
    main('check' in sys.argv)
