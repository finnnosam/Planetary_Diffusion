"""Locate the deep gravity error using the fixed-velocity adjoint."""
from replace260 import (np,mf,D,save,OUT,base,L,R,CODES,cases,data,observed,MODELS,
                        geoids,prod,networks,margin,CubeSphere,projection,Shell,K,G,evaluate,score)
from membrane260 import basis,solve
from global256 import region,synth
from compare257 import columns
from audit259 import thermal
from states259 import read


def gains(r,law):
    h = np.zeros((len(r),32))
    for l,op in enumerate(basis(tuple(r),'continuation'),1):
        h[:,l] = op['geo']@solve(op,np.eye(len(r)),np.zeros(len(r)),law,np.zeros(len(r)))
    return h[:,D]


def split(r,x,law):
    z = (R-r)/1e3
    keep = (z>=1700)&(z<2500)
    part = x[keep].copy()
    part[:,0] = 0.
    return part,gains(r,law)[keep]


def spatial(pair,grad,n):
    cell,area = region(n)
    out = np.zeros((2,36))
    for v,k in zip(*pair):
        field = synth(v,n)
        cost = area*synth(grad*k,n)/(4*np.pi)
        for i,d in enumerate([field.clip(min=0.),field.clip(max=0.)]):
            out[i] += np.bincount(cell.ravel(),(cost*d).ravel(),36)
    return out


def main():
    g = CubeSphere(217)
    grid = base.Thermal(48,1,L)
    shell = Shell(383,768)
    dist = margin(g,networks(g,1)[1],shell.n)
    v = projection(g,1,383)*np.exp(-.5*np.maximum(shell.q-2.,0.)*(50000/R)**2)
    mass = shell.force(v,K*(dist>=100))[1][shell.d<=31]*(D>0)
    vel = v[None,:,shell.d<=31]
    tests,places,heat = [],[],[]
    for code in CODES:
        for p,k,file in cases(code):
            if p!='continuation' or k=='cold':
                continue
            with np.load(file) as f:
                _,z,law = data(grid,f,k)
                x = f['x'][0]
            def moving(x,t):
                y = evaluate(grid.r,x[None],t[None],law,vel,p)[0][0]
                y[0] += mass*4*np.pi*mf.GRAV_CONST*R/(G*(2*D+1))
                y[1] += mass/3300.
                return y
            current = moving(x,z[0])[0]
            for mode in ('core','flux'):
                key = 'full' if law=='P' else 'dynamic'
                stem = OUT/f'{code}-{key}-{mode}'
                log = read(stem.with_suffix('.csv'))
                with np.load(stem.with_suffix('.npz')) as f:
                    a = f['x']
                    y = moving(a,thermal(grid,f['temp']))
                    heat.append(dict(code=code,law=law,mode=mode,tw=log[-1]['tw'],
                                     basal=log[-1]['basal_K'],warmest=f['temp'].min(),
                                     **columns((R-grid.r)/1000,a),**score(y)))
            sim = split(grid.r,x,law)
            orig = (sim[0]*sim[1]).sum(0)
            for model in MODELS:
                depth,fast,slow = observed(model)
                ref = split(R-depth*1000,fast+slow,law)
                obs = (ref[0]*ref[1]).sum(0)
                delta = obs-orig
                ratio = np.sqrt(prod(obs,obs)/prod(orig,orig))
                for label,n in geoids():
                    meta = dict(code=code,law=law,model=model,ref=label)
                    def vr(a):
                        d = current+a-n
                        return 1.-prod(d,d)/prod(n,n)
                    # Oracle bounds only. Even independent gains at each degree
                    # cannot rotate the degree's vector of harmonic coefficients.
                    def best(a):
                        return a*(prod(n-current,a)/prod(a,a))
                    scalar = vr(best(orig))
                    separate = vr(sum(best(orig*(D==l)) for l in range(2,9)))
                    grad = ((2*n-2*current-delta)/prod(n,n))*((D>=2)&(D<=8))
                    s = spatial(ref,grad,180)-spatial(sim,grad,180)
                    np.testing.assert_allclose(s.sum(),vr(delta)-vr(0),atol=1.e-9)
                    tests.append(dict(**meta,start=vr(0),omit=vr(-orig),ratio=ratio,
                                      scalar=scalar,separate=separate,
                                      amplitude=vr(orig*(ratio-1)),pattern=vr(obs/ratio-orig),
                                      degree2=vr(delta*(D==2)),rest=vr(delta*(D>2)),both=vr(delta),
                                      positive=s[0].sum(),negative=s[1].sum()))
                    for j,(a,b) in enumerate(s.T):
                        places.append(dict(**meta,cell=j,west=j%6*60,south=j//6*30-90,
                                           positive=a,negative=b,total=a+b))
    save(OUT/'deep.csv',tests)
    save(OUT/'places.csv',places)
    save(OUT/'heat.csv',heat)


if __name__=='__main__':
    main()
