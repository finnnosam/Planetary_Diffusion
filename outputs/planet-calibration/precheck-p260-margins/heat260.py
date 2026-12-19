"""Repeat the two pass 247 basal conditions with the prescribed lid."""
from run260 import (np,prev,OUT,sys,PROFILES,R,B,mf,patch,run255,lid258,kernels,partial)
from states259 import Pair,L,Lid,curl,potential,faces,transport,base,PER_K,save,adjoint,DRHO
from thermal247 import PER_J,SEC,WALL
from phase252 import Phase,shift


def signed(self,c,l,t):
    cold = (np.einsum('k,kij->ij',self.weights,c)+self.upper)/PER_K
    up = shift(cold)
    self.rows.append(dict(t=t))
    s = adjoint(DRHO*(up-(up*self.g.area).sum()/(4*np.pi))*self.g.area,l)
    s[0] = 0.
    return s


def replay(code,key,mode):
    exp = Pair(code,48,1,L)
    g,e = exp.g,exp.e
    lid = Lid(g,key)
    law = exp.laws['P' if key=='full' else 'T']
    phase = exp.laws['T'].phase
    a,b = np.zeros((2,*g.shape))
    paid = lost = warm = cool = out = 0.
    rows = []
    for t in range(250,0,-1):
        c = a-b
        x = g.thermal(c,L)+g.incoming(e,t,L)
        s = law.evaluate(e,c,x,t,L)
        change,spin = lid.correction(x,t,s)
        q = faces(g,potential(g,np.vstack((x,s)))+change)
        vol,heat = base.injection(g,e,t-1,1.)
        for f,v in zip(q,exp.ex.flux(vol)):
            f += v
        south,east = curl(spin,48)
        q[1][:] += south
        q[2][:] += east
        cfl,err = base.check(q,g.volume,g.layer,vol)
        assert err<1.e-10
        sub = max(1,int(np.ceil(cfl/.45)))
        paid += heat.sum()
        for _ in range(sub):
            lost += sum(transport(a,g.volume,q,1./sub))
            out += sum(transport(b,g.volume,q,1./sub))
            a[g.layer] += heat*(1./sub)/g.volume[g.layer]
        before = warm+cool
        if mode=='core':
            cool -= g.conduct(a,1.,0.)
            warm += g.conduct(b,1.,WALL)
        else:
            assert mode=='flux'
            g.conduct(a,1.)
            g.conduct(b,1.)
            amount = 15.e12*SEC*PER_J
            b[-1] += (amount/(4*np.pi))*g.area/g.volume[-1]
            warm += amount
        error = max(abs((a*g.volume).sum()+lost-paid+cool)/max(1.,paid),
                    abs((b*g.volume).sum()+out-warm)/max(1.,warm))
        assert min(a.min(),b.min())>=0.
        assert error<1.e-10
        rows.append(dict(age=t-1,tw=(warm+cool-before)/SEC/PER_J/1.e12,error=error,
                         basal_K=np.sum((b[-1]-a[-1])*g.area)/(4*np.pi)*1500/WALL))
    np.testing.assert_allclose(paid,float(prev.read(prev.dest(code,48,key)/'checks.csv')[-1]['paid']),rtol=1.e-12)
    phase.pending(e,0)
    temp = (np.einsum('k,kij->ij',phase.weights,a-b)+phase.upper)/PER_K
    x = g.thermal(a-b,31)+g.incoming(e,0,31)
    stem = OUT/f'{code}-{key}-{mode}'
    np.savez(stem,x=x,temp=temp,hot=g.thermal(b,31))
    save(stem.with_suffix('.csv'),rows)
    print(stem.name,rows[-1])


if __name__=='__main__':
    sheet = mf.FlowKernels(R,[B],*PROFILES['continuation'],31)
    with patch.object(run255,'Thermal',partial(run255.Thermal,profile='continuation')), \
         patch.multiple(lid258,SHEET=sheet,kernels=lambda _,r:kernels('continuation',r)), \
         patch.object(Phase,'load',signed):
        replay(*sys.argv[1:])
