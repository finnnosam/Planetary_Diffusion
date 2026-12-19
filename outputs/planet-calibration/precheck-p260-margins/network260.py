"""Imposed endpoints including weak deformation networks and membrane curvature."""
from plates260 import (ROOT,forced,CubeSphere,projection,margin,Shell,scale,K,
                        R,np,mf,OUT,save)
from compare260 import base,L,cases,CODES,data,evaluate,budget,score
from membrane260 import G,D


def networks(g,age):
    labels,_,_ = forced.load_stage(ROOT/'stages',age,g)
    with np.load(ROOT/'stages'/f'{age:03}.npz') as f:
        ids = f['network'][np.isfinite(f['velocity']).all(1)]
    extra = labels.astype(np.int64).copy()
    extra[ids] = extra.max()+1+np.arange(len(ids))
    return labels,extra


def main():
    g = CubeSphere(217)
    grid = base.Thermal(48,1,L)
    rows,profiles = [],[]
    inputs = {}
    for code in CODES:
        for p,k,file in cases(code):
            if p=='continuation' and k!='cold':
                with np.load(file) as f:
                    _,z,law = data(grid,f,k)
                    inputs[code,law] = f['x'][0],z[0]
    for age in (1,112):
        v = projection(g,age,383)
        for n in (512,768):
            shell = Shell(383,n)
            low = shell.d<=31
            ref,ext = [margin(g,j,n) for j in networks(g,age)]
            assert (ext<=ref).all()
            for l in (191,319,383):
                for sigma in (50.,100.):
                    u = v*np.exp(-.5*np.maximum(shell.q-2.,0.)*(sigma*1000/R)**2)*(shell.d<=l)
                    for name,distance in [('edge',ref),('network',ext)]:
                        weight = K*(distance>=100.)
                        force,mass = shell.force(u,weight)
                        m = mass[low]*(D>0)
                        cost = shell.dot(u,force)*scale
                        meta = dict(age=age,n=n,degree=l,sigma=sigma,mask=name,
                                    weak=(shell.area*(weight==0)).sum()/(4*np.pi),cost=cost)
                        rows.append(meta)
                        if age!=1:
                            continue
                        for (code,law),(x,z) in inputs.items():
                            drag = shell.drag(law)
                            high = scale*shell.dot(u,u*drag*(~low))
                            y,w = evaluate(grid.r,x[None],z[None],law,u[None,:,low],'continuation')
                            part = budget(w,0,1,31)
                            y[0,0] += m*4*np.pi*mf.GRAV_CONST*R/(G*(2*D+1))
                            y[0,1] += m/3300.
                            profiles.append(dict(**meta,code=code,law=law,body=part['body'],
                                                 basal=part['lid']+high,external=part['lid']+high+cost,
                                                 **score(y[0])))
            print(rows[-1],flush=True)
    save(OUT/'network.csv',rows)
    save(OUT/'imposed.csv',profiles)


if __name__=='__main__':
    main()
