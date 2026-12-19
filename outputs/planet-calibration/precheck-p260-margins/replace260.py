"""Hold motion and thermal phase forcing fixed. Replace signed loads by depth."""
from network260 import (networks,CubeSphere,projection,margin,Shell,G,D,K,R,mf,np,
                        OUT,base,L,CODES,cases,data,evaluate,save,score)
from audit259 import observed,MODELS
from budget232 import geoids,prod


def bands(z,x):
    # Keep each field on its native load radii.
    i = np.searchsorted([660.,1000.,1700.,2500.],z,side='right')
    return x[None]*(i[None,:,None]==np.arange(5)[:,None,None])


def main():
    g = CubeSphere(217)
    grid = base.Thermal(48,1,L)
    layer = Shell(383,768)
    dist = margin(g,networks(g,1)[1],layer.n)
    v = projection(g,1,383)*np.exp(-.5*np.maximum(layer.q-2.,0.)*(50000/R)**2)
    mass = layer.force(v,K*(dist>=100))[1][layer.d<=31]*(D>0)
    vel = v[None,:,layer.d<=31]
    rows,parts = [],[]
    for model in MODELS:
        depths,fast,slow = observed(model)
        obs = bands(depths,fast+slow)
        for code in CODES:
            for p,k,file in cases(code):
                if p!='continuation' or k=='cold':
                    continue
                with np.load(file) as f:
                    _,z,law = data(grid,f,k)
                    x = f['x'][0]
                def moving(r,a):
                    y = evaluate(r,a[None],z[:1],law,vel,p)[0][0]
                    y[0] += mass*4*np.pi*mf.GRAV_CONST*R/(G*(2*D+1))
                    y[1] += mass/3300.
                    return y
                # Differences use a fixed surface, including induced pressure
                # and interface changes. Linearity must recover the full swap.
                def fixed(r,a):
                    return evaluate(r,a,np.zeros((5,len(D))),law,
                                    np.zeros((5,2,len(D))),p)[0]
                r = R-depths*1000
                delta = fixed(r,obs)-fixed(grid.r,bands((R-grid.r)/1000,x))
                y = moving(grid.r,x)
                target = moving(r,fast+slow)
                np.testing.assert_allclose(y+delta.sum(0),target,atol=.0001,rtol=1.e-6)
                meta = dict(code=code,law=law,model=model)
                changes = dict(upper=delta[0],shallow=delta[1],middle=delta[2],
                               deep=delta[3],base=delta[4])
                for name,field in dict(original=y*0,**changes,below=delta[3:].sum(0),
                                       lower=delta[1:].sum(0),all=delta.sum(0)).items():
                    rows.append(dict(**meta,change=name,**score(y+field)))
                for ref,n in geoids():
                    grad = (2*n-y[0]-target[0])/prod(n,n)
                    values = {name:prod(a[0],grad) for name,a in changes.items()}
                    diff = prod(target[0]-y[0],grad)
                    np.testing.assert_allclose(sum(values.values()),diff)
                    parts.append(dict(**meta,ref=ref,diff=diff,**values))
    save(OUT/'replace.csv',rows)
    save(OUT/'attribution.csv',parts)


if __name__=='__main__':
    main()
