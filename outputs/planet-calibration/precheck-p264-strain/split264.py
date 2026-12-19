"""Loss attribution at the realised solution. No intervention in the dynamics."""
from pulse264 import OUT,np,mf,R,J,path,prod,save
from score264 import model,ledger,NORM,CONTROL
from budget232 import geoids


def allocate(a,b,pieces,meta,rows):
    np.testing.assert_allclose(sum(pieces.values()),b-a,atol=1.e-6)
    result = {}
    for key,ref in geoids():
        grad = (2*ref-a-b)/prod(ref,ref)
        result[key] = {k:prod(grad,v) for k,v in pieces.items()}
        np.testing.assert_allclose(sum(result[key].values()),
            (prod(ref-a,ref-a)-prod(ref-b,ref-b))/prod(ref,ref),atol=1.e-6)
    for k,v in pieces.items():
        rows.append(dict(**meta,component=k,zonal=v[J].real/NORM,
                         **{label:g[k] for label,g in result.items()}))


def stress(code,case,rows):
    g = model(case)
    s = g.op.s
    with np.load(OUT/case/path(code).name) as f:
        x = f['x'][0]
    a = g.k.geoid(x)
    b = a.copy()
    delta,_ = s.viscosity(x,g.op.contrast,g.op.mode,g.op.scale)
    q = s.solve(x,delta)
    b[s.low] = q['geoid']
    num = a*0
    num[s.low] = s.solve(x,0*delta)['geoid']-a[s.low]
    pieces = dict(numerical=num)
    level = np.searchsorted([1000.,1700.,2500.],s.depth,side='right')
    factor = 4*np.pi*mf.GRAV_CONST*R/(mf.G*(2*s.l+1))*(s.l>0)
    for j,label in enumerate(('shallow','middle','deep','base')):
        w = delta*s.area*(level==j)[:,None]
        ww = np.tile(w,(1,2))
        core,top = -s.m.complex(s.perturb(q['u'],(w,ww,ww))[-2:])
        for key,v in [('surface',top),('core',core*(g.k.c/R)**s.l)]:
            part = a*0
            part[s.low] = factor*v
            pieces[key+'_'+label] = part
    allocate(a,b,pieces,dict(code=code,case=case,reference='radial'),rows)


def sources(code,case):
    g = model('original')
    d = ledger(code,case in ('older','inherited','cycle1','cycle2'))
    with np.load(OUT/case/path(code).name) as f:
        x = f['x'][0]
        ids,p,z,live = [f[k] for k in ('ids','pos','z','live')]
        old = d['burial'][ids]>=250.
        inherited = g.loads(p[old],z[old],d['mass'][ids[old]]*live[old])
        hot = g.loads(f['hp'],f['hz'],-f['hm'])
    return g.k.geoid(x),dict(old=g.k.geoid(inherited),heat=g.k.geoid(hot),
                              recent=g.k.geoid(x-inherited-hot))


def main():
    rows,delta = [],[]
    for case in ('full','mean','poloidal','mild','inherited','sharp','fine','normalized','balanced'):
        for code in ('local','earth'):
            stress(code,case,rows)
        model.cache_clear()
    for code in ('local','earth'):
        saved = {case:sources(code,case) for case in (*CONTROL,'full','inherited')}
        for prior,case in [('original','older'),('full','inherited'),('older','inherited'),
                           ('original','full'),('older','cycle1'),('older','cycle2')]:
            a,u = saved[prior]
            b,v = saved[case]
            allocate(a,b,{k:v[k]-u[k] for k in u},dict(code=code,case=case,reference=prior),delta)
    save(OUT/'stress.csv',rows)
    save(OUT/'supply.csv',delta)


if __name__=='__main__':
    main()
