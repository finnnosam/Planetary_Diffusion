"""Keep physical volume injection and the original pre-660 ledger. Replace the flow solve."""
import sys
from unittest.mock import patch
import numpy as np
from weak246 import OUT, Solver, TEMP, L, save, synth
from flow245 import Shell, PARTIAL
import run245


def tag(name,contrast=100,mode='lateral',rings=16,refine=1,limit=8,steps=1):
    return f'{name}-{contrast}-{mode}-{rings}-{refine}-{limit}-{steps}'


class Viscous(Shell):
    def __init__(self,n,grid_refine,limit,contrast,mode,rings,refine):
        super().__init__(n,grid_refine,limit)
        assert n%rings==0 and limit<rings and grid_refine==1
        assert mode in ('lateral','mean') and contrast>=1
        self.contrast = contrast
        self.mode = mode
        self.block = n//rings
        self.solver = Solver(self.faces,limit,rings,refine,(self.block-1)*np.pi/(2*n))
        self.steps = []

    def loads(self,mass,l):
        # Save the freely transported field before the separate kinematic upper
        # arrivals are added. They apply load but do not stiffen the lower shell.
        self.c = mass/self.volume
        return super().loads(mass,l)

    def viscosity(self):
        sol = self.solver
        block,m = self.block,sol.n
        cold = self.c*TEMP[:,None,None]
        delta = np.expm1((np.log(self.contrast)/1300.)*cold)
        # Integrate viscosity over angular blocks, sampling the same temperature
        # grid at every solver resolution. Retain its area mean in the mean arm.
        coarse = (delta*self.area).reshape(51,m,block,2*m,block).sum((2,4))/sol.area[None,:,None]
        if self.mode=='mean':
            coarse[:] = (coarse*sol.area[None,:,None]).sum((1,2))[:,None,None]/(4*np.pi)
        self.peak = float(1+coarse[7:].max())
        self.coldest = float(cold[7:].max())
        return coarse[np.floor((sol.depth-300)/50).astype(int)]

    def sheet(self,x,raw,mode,l):
        assert mode=='partial'
        delta = self.viscosity()
        take = run245.mf.alm_l(l)<=self.limit
        a = self.solver.solve(x[:,take],delta)
        self.solution = a
        s = super().sheet(x,raw,mode,l)
        s[take] = a['s']
        self.steps.append(dict(step=len(self.steps),iterations=a['iterations'],residual=a['residual'],
                               peak=self.peak,cold=self.coldest,power=a['power']))
        if l==31:
            self.final = self.combine(x,s,a)
        return s

    def combine(self,x,s,a):
        # Higher degrees remain the radial response. All solved degrees use
        # their own two boundary reactions and transition gravity.
        n = PARTIAL.geoid(x)
        h,v = PARTIAL.surface(x)
        h /= 3300.
        take = L<=self.limit
        n[take],h[take],v[take] = a['n'],a['h'],a['v']
        return dict(x=x,n=n,h=h,s=s,v=v,concentration=self.c)

    def flux(self,x,s):
        return self.faces_from_potential(np.stack([synth(a,self.n,self.limit) for a in self.solution['f']]))


def run(name,contrast=100,mode='lateral',rings=16,refine=1,limit=8,steps=1,labels=None):
    key = tag(name,contrast,mode,rings,refine,limit,steps)
    folder = OUT/key
    folder.mkdir(exist_ok=True,parents=True)
    model = Viscous(48,1,limit,contrast,mode,rings,refine)
    def result(x,s):
        return model.final['n'],model.final['h']
    with patch.multiple(run245,OUT=folder,Shell=lambda *_:model,response=result):
        list(run245.replay(name,'volumepartial',48,1,steps,limit,labels=labels))
    if labels is not None:
        return
    np.savez(folder/'final.npz',**model.final)
    save(folder/'solver.csv',model.steps)
    print(key,'max iterations',max(r['iterations'] for r in model.steps))


if __name__=='__main__':
    run(sys.argv[1],int(sys.argv[2]),sys.argv[3],*map(int,sys.argv[4:]))
