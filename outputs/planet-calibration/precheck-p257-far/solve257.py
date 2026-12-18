"""Re-solve in another frame or omit selected buoyancy in the original frame."""
import sys
import numpy as np
from run257 import OUT,Pair,L,masks,transport,save,base
from frames257 import change
from younger255 import Young


def split(d):
    peak,rest,_ = masks(d)
    return [peak,rest&(d['burial']>=125),rest&(d['burial']<100)]


def solve(code,mode):
    exp = Pair(code,48,1,L)
    g,e,d = exp.g,exp.e,exp.d
    key = mode
    if mode in ('rotate_host','matched','matched_older'):
        from hosts257 import corrected
        assert code=='local'
        e,d = corrected(exp,mode!='rotate_host')
        mode = 'older' if mode=='matched_older' else 'full'
    frame = mode in ('701','101')
    window = mode in ('0','25','50','75','125','150','175','200','225','ancient')
    if frame:
        change(e,g,int(mode))
    elif not window:
        assert mode in ('older','peak','both','full','later','sides')
    dest = OUT/f'{code}-tie{key}'
    dest.mkdir(exist_ok=True)
    labels = Young(g,e)
    labels.masks = split(d)
    if window:
        peak,rest,_ = masks(d)
        use = (d['burial']>=150 if mode=='ancient' else
               (d['burial']>=int(mode))&(d['burial']<int(mode)+25))
        labels.masks = [peak,rest&use,rest&~use]
    c = np.zeros(g.shape)
    log = []
    for t in range(249,-1,-1):
        driver = c
        if window or mode in ('older','both','sides'):
            driver = driver-labels.tags[1]
        if mode in ('later','sides'):
            driver = driver-labels.tags[2]
        if mode in ('peak','both'):
            driver = driver-labels.tags[0]
        assert driver.min()>-1.e-10
        x = g.thermal(driver,L)+g.incoming(e,t+1,L)
        q = g.flow(x)
        vol,heat = base.injection(g,e,t,1.)
        for a,b in zip(q,exp.ex.flux(vol)):
            a += b
        cfl,err = base.check(q,g.volume,g.layer,vol)
        assert err<1.e-10
        sub = max(1,int(np.ceil(cfl/.45)))
        h = 1./sub
        labels.start(t)
        for _ in range(sub):
            labels.step(c,q,h)
            transport(c,g.volume,q,h)
            c[g.layer] += heat*h/g.volume[g.layer]
        labels.diffuse(c,1.)
        labels.finish(c)
        log.append(dict(t=t,err=err,paid=heat.sum(),volume=vol.sum()))
        if t%50==0:
            print(code,mode,t,flush=True)
    peak,earlier,remainder = labels.tags
    normal = np.stack([peak,earlier+remainder,c-labels.tags.sum(0)])
    np.testing.assert_allclose(normal.sum(0),c,atol=1.e-10,rtol=1.e-10)
    if key=='full':
        with np.load(OUT/f'{code}-48/thermal.npz') as f:
            np.testing.assert_allclose(normal,f['normal'],atol=1.e-10,rtol=1.e-10)
    np.testing.assert_allclose(sum(r['paid'] for r in log),d['mass'][e.enter>=0].sum(),rtol=1.e-12)
    np.testing.assert_allclose(sum(r['volume'] for r in log),d['area'][e.enter>=0].sum()*95000,rtol=1.e-12)
    save(dest/'checks.csv',log)
    np.savez(dest/'thermal.npz',normal=normal,cross=e.cross[e.enter>=0],peak_mask=labels.masks[0][e.enter>=0])


if __name__=='__main__':
    solve(*sys.argv[1:])
