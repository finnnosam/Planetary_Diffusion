"""Annual solutions and decomposed flow for paired mantle boundary tests."""
from pathlib import Path
import sys
import numpy as np
sys.path.insert(0,str(Path(__file__).resolve().parents[1]/'precheck-p257-far'))
from run257 import Pair,base,L,R,save,read,transport,masks,potential,faces,CODES,dest as prior,OUT as BEFORE
from boundary252 import finish
from younger255 import Young

OUT = BEFORE.parent/'earth-boundary-258'
OUT.mkdir(exist_ok=True)


def dest(code,n,key):
    return OUT/f'{code}-{n}-{key}'


def run(code,n,key):
    folder = dest(code,n,key)
    folder.mkdir(exist_ok=True)
    exp = Pair(code,n,1,L)
    g,e,d = exp.g,exp.e,exp.d
    lid = None
    if key in ('fixed','conv','full','nospin','dynamic','buriedP','buriedT'):
        from lid258 import Lid,curl
        lid = Lid(g,key)
    else:
        assert key in ('P','T','PT','TP')
    labels = Young(g,e)
    labels.masks = masks(d)
    c = np.zeros(g.shape)
    z = (R-g.r[:-8])/1.e3
    paid = lost = volume = 0.
    log,ps,flux,swirl = [],[],[],[]
    for t in range(249,-1,-1):
        upper = g.incoming(e,t+1,L)
        x = g.thermal(c,L)+upper
        label = ('T' if lid.pressure else 'P') if lid else (key[0] if t>=125 else key[-1])
        law = exp.laws[label]
        s = law.evaluate(e,c,x,t+1,L)
        p = potential(g,np.vstack((x,s)))
        if t<125:
            terms = [potential(g,np.vstack((v,np.zeros_like(s)))) for v in
                     (g.thermal(labels.tags[0]+labels.tags[1],L),upper)]
            terms.append(g.k[:,:,-1]*s)
        if lid:
            shift,spin = lid.correction(x,t+1,s)
            p += shift
            if t<125:
                terms.append(shift)
                swirl.append(spin)
        q = faces(g,p)
        vol,heat = base.injection(g,e,t,1.)
        if t<125:
            ps.append(np.stack([p,*terms]))
            flux.append(vol)
        for a,b in zip(q,exp.ex.flux(vol)):
            a += b
        if lid:
            south,east = curl(spin,n)
            q[1][:] += south
            q[2][:] += east
        cfl,err = base.check(q,g.volume,g.layer,vol)
        assert not q[0][-1].any()
        err = max(err,abs(q[0][0].sum()+vol.sum())/max(1.,abs(q[0][0]).sum(),vol.sum()))
        sub = max(1,int(np.ceil(cfl/.45)))
        h = 1./sub
        labels.start(t)
        paid += heat.sum()
        volume += vol.sum()
        for _ in range(sub):
            labels.step(c,q,h)
            lost += sum(transport(c,g.volume,q,h))
            c[g.layer] += heat*h/g.volume[g.layer]
        labels.diffuse(c,1.)
        labels.finish(c)
        err = max(err,abs((c*g.volume).sum()+lost-paid)/max(1.,paid))
        assert err<1.e-10 and c.min()>=0.
        log.append(dict(t=t,err=err,paid=paid,volume=volume,lost=lost,sub=sub))
        if t%50==0:
            print(code,n,key,t,sub,flush=True)
    np.testing.assert_allclose(labels.tags.sum(0),c,atol=1.e-10,rtol=1.e-10)
    np.testing.assert_allclose([paid,volume],[d['mass'][e.enter>=0].sum(),
                               d['area'][e.enter>=0].sum()*95000],rtol=1.e-12)
    x = g.thermal(c,31)+g.incoming(e,0,31)
    ys = {k:finish(g,x,v.evaluate(e,c,x,0,31)) for k,v in exp.laws.items()}
    if lid:
        ys[key] = lid.endpoint(x,lid.velocity(1)[0],ys['T'][2])
    np.testing.assert_allclose(ys['P'],base.endpoint(g,x,'partial'),atol=1.e-8)
    if key=='P':
        with np.load(prior(code,n)/'thermal.npz') as f:
            np.testing.assert_allclose(labels.tags,f['normal'],atol=1.e-10,rtol=1.e-10)
        with np.load(prior(code,n)/'flow.npz') as f:
            np.testing.assert_array_equal(f['p'][:125],np.stack(ps[::-1])[:,0])
    save(folder/'checks.csv',log)
    np.savez(folder/'result.npz',x=x,z=z,labels=labels.tags,**ys)
    np.savez(folder/'flow.npz',p=ps[::-1],vol=flux[::-1],**({'spin':swirl[::-1]} if lid else {}))


if __name__=='__main__':
    run(sys.argv[1],int(sys.argv[2]),sys.argv[3])
