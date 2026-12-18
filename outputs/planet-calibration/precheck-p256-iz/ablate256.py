"""Re-solve the full history with only the tagged buoyancy feedback changed."""
import sys
import numpy as np
from run256 import Pair, base, OUT, L, R, save, transport
from younger255 import Young


def replay(code,bits,profile='sh08',*,atlantic=False):
    assert bits in ('00','01','10','11')
    exp = Pair(code,48,1,L)
    e = exp.e
    g = exp.g if profile=='sh08' else base.Thermal(48,1,L,profile=profile)
    c = np.zeros(g.shape)
    labels = Young(g,e)
    if atlantic:
        assert bits=='11' and profile=='sh08'
        far = e.d['donor']==902
        host = e.d['host']==101
        labels.masks = [far&host,far&~host,~far]
    else:
        labels.masks = labels.masks[1:]
        labels.active = labels.active[:2]
        labels.tags = labels.tags[:2]
        labels.net = labels.net[:2]
    cost = np.array([v=='0' for v in bits])
    dest = OUT/(f'{code}-atlantic' if atlantic else f'{code}-{bits}-{profile}')
    dest.mkdir(exist_ok=True)
    z = (R-g.r[:-8])/1000
    paid = export = 0.
    log = []
    for t in range(249,-1,-1):
        driver = c
        if t<100 and cost.any():
            driver = c-labels.tags[cost].sum(0)
            assert driver.min()>-1.e-10
        x = g.thermal(driver,L)+g.incoming(e,t+1,L)
        q = g.flow(x)
        vol,heat = base.injection(g,e,t,1.)
        for v,w in zip(q,exp.ex.flux(vol)):
            v += w
        cfl,err = base.check(q,g.volume,g.layer,vol)
        err = max(err,abs(q[0][0].sum()+vol.sum())/max(1.,abs(q[0][0]).sum(),vol.sum()))
        sub = max(1,int(np.ceil(cfl/.45)))
        h = 1./sub
        labels.start(t)
        paid += heat.sum()
        for _ in range(sub):
            labels.step(c,q,h)
            export += sum(transport(c,g.volume,q,h))
            c[g.layer] += heat*h/g.volume[g.layer]
        labels.diffuse(c,1.)
        labels.finish(c)
        err = max(err,abs((c*g.volume).sum()+export-paid)/max(1.,paid))
        assert err<1.e-10 and c.min()>=0
        log.append(dict(t=t,error=err,paid=paid))
    full = g.thermal(c,31)+g.incoming(e,0,31)
    tags = np.stack([g.thermal(v,31) for v in labels.tags])
    masses = (labels.tags*g.volume).sum((2,3))
    supply = [e.d['mass'][mask&(e.enter>=0)].sum() for mask in labels.masks]
    if bits=='11' and profile=='sh08':
        with np.load(OUT/f'{code}-control'/'final.npz') as f:
            np.testing.assert_array_equal(full,f['full'])
            np.testing.assert_array_equal(c,f['c'])
            if atlantic:
                np.testing.assert_allclose(labels.tags.sum(0),c,atol=1.e-10,rtol=1.e-10)
                np.save(dest/'pair.npy',labels.tags[0]*g.volume)
            else:
                np.testing.assert_allclose(tags.sum(0),f['label'],atol=1.e-8)
    np.savez(dest/'final.npz',full=full,label=tags.sum(0),tags=tags,masses=masses,supply=supply,
             z=z,y=base.endpoint(g,full,'partial'))
    save(dest/'checks.csv',log)
    print(dest.name,'below 2100',masses[:,z>=2100].sum(1)/supply)


if __name__=='__main__':
    if sys.argv[2]=='atlantic':
        replay(sys.argv[1],'11',atlantic=True)
    else:
        replay(*sys.argv[1:])
