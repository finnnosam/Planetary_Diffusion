"""Replay the pass 258 transport and save dated loads without passive labels."""
from pathlib import Path
import sys
import numpy as np
sys.path.insert(0,str(Path(__file__).resolve().parents[1]/'precheck-p258-boundary'))
from run258 import Pair,R,L,base,transport,potential,faces,CODES,dest,save,read,OUT as LAST
from lid258 import Lid,curl,D
from phase252 import PER_K,shift,DRHO,RHO
from flow245 import mf,B,adjoint

OUT = LAST.parent/'earth-work-259'
OUT.mkdir(exist_ok=True)
KEYS = ('P','T','full','dynamic')


def path(code,key):
    return OUT/f'{code}-{key}.npz'


def run(code,key,variant=''):
    exp = Pair(code,48,1,L)
    g,e = exp.g,exp.e
    lid = Lid(g,key) if key in ('full','dynamic') else None
    label = 'T' if key in ('T','dynamic') else 'P'
    phase = exp.laws['T'].phase
    c = np.zeros(g.shape)
    log = []
    paid = lost = 0.
    for age in range(250,-1,-1):
        if age%5==0:
            x = g.thermal(c,31)+g.incoming(e,age,31)
            p,t = [exp.laws[k].evaluate(e,c,x,age,31) for k in ('P','T')]
            cold = np.einsum('k,kij->ij',phase.weights,c)/PER_K
            log.append((x,p,t,cold,phase.upper/PER_K))
            if age==0:
                break
        x = g.thermal(c,L)+g.incoming(e,age,L)
        s = exp.laws[label].evaluate(e,c,x,age,L)
        pot = potential(g,np.vstack((x,s)))
        if lid:
            change,spin = lid.correction(x,age,s)
            pot += change
        q = faces(g,pot)
        vol,heat = base.injection(g,e,age-1,1.)
        for a,b in zip(q,exp.ex.flux(vol)):
            a += b
        if lid:
            south,east = curl(spin,48)
            q[1][:] += south
            q[2][:] += east
        cfl,err = base.check(q,g.volume,g.layer,vol)
        assert err<1.e-10
        sub = max(1,int(np.ceil(cfl/.45)))
        paid += heat.sum()
        for _ in range(sub):
            lost += sum(transport(c,g.volume,q,1./sub))
            c[g.layer] += heat*(1./sub)/g.volume[g.layer]
        g.conduct(c,1.)
        assert abs((c*g.volume).sum()+lost-paid)<1.e-10*max(1.,paid)
    if not variant:
        with np.load(dest(code,48,key)/'result.npz') as f:
            np.testing.assert_array_equal(x,f['x'])
            np.testing.assert_array_equal(p,f['P'][2])
            np.testing.assert_array_equal(t,f['T'][2])
    else:
        assert g.p.eta[-1]==g.p.eta[-2]
        if lid:
            assert lid.free.eta[-1]==g.p.eta[-1]
        np.testing.assert_allclose(paid,float(read(dest(code,48,key)/'checks.csv')[-1]['paid']),rtol=1.e-12)
    np.savez(path(code,key+variant),**dict(zip(('x','p','t','free','upper'),map(np.stack,zip(*log[::-1])),strict=True)))
    print(code,key,len(log),flush=True)


if __name__=='__main__':
    run(*sys.argv[1:])
