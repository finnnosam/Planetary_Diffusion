"""Paired degree budgets. Rates in TW, surface traction in MPa, relief in metres."""
from functools import lru_cache
import numpy as np
from states259 import (OUT,LAST,base,L,KEYS,CODES,path,dest,save,adjoint,
                       shift,DRHO,RHO,mf,R,D)
from work259 import H,G,W,TW,operators,solve
from profiles247 import observed,score,MODELS,PROFILES
from motion258 import project,UNIT
from budget232 import sites,cap_filter
from planet_reviews.force_balance_earth import evaluate_params
from planet_grid.paths import DATA


def thermal(g,temp,linear=False):
    z = shift(temp,linear)
    s = adjoint(DRHO*(z-(z*g.area).sum()/(4*np.pi))*g.area,31)
    s[0] = 0.
    return s


def velocities():
    m = evaluate_params()
    g,pid = m['g'],m['pid']
    out = {}
    for name,field in [('bird','w_obs'),('torque','w')]:
        v = np.cross(np.array([m[field][k] for k in range(m['K'])])[pid],g.xyz)*R
        out[name] = project(g,v*UNIT)/UNIT
    return out


@lru_cache(None)
def basis(radii,profile):
    return [operators(np.array(radii),l,profile) for l in range(1,32)]


def evaluate(radii,x,cold,law,vel,profile='sh08'):
    # Time, load radius, harmonic. Solve each degree for every time and order.
    n = len(x)
    y = np.zeros((n,3,len(D)),complex)
    columns = []
    ops = basis(tuple(radii),profile)
    for l,op in enumerate(ops,1):
        use = D==l
        q = l*(l+1)
        def flat(a):
            return a[:,use].ravel()
        a = x[:,:,use].transpose(1,0,2).reshape(len(radii),-1)
        v = None if vel is None else flat(vel[:,0])
        swirl = np.zeros(a.shape[1]) if vel is None else flat(vel[:,1])
        b = solve(op,a,flat(cold),law,v)
        actual = op['v']@b
        if v is not None:
            np.testing.assert_allclose(actual,v,atol=1.e-20,rtol=0.)
        normal = op['force']@b
        def total(value):
            return value.reshape(n,-1)@W[use]
        def power(value):
            return total(value.real)/TW
        def norm(z):
            return total(abs(z)**2)*q/(4*np.pi)
        sheet,traction = b[-2:]
        parts = (normal*b.conj()).real
        body = power(parts[:-2].sum(0))
        phase = power(parts[-2])
        pol = power(parts[-1])
        tor = power(q*R*H*op['tor']*abs(swirl)**2)
        dissip = [power((b.conj()*(matrix@b)).sum(0)+factor*abs(swirl)**2)
                  for matrix,factor in zip(op['parts'],op['swirl'])]
        total_d = sum(dissip)
        balance = body+phase+pol+tor-total_d
        err = abs(balance)/np.maximum(1.e-12,total_d)
        assert max(err)<1.e-6,(l,max(err))
        columns.append(dict(body=body,phase=phase,pol=pol,tor=tor,lid=pol+tor,
                            diss=total_d,outer=dissip[1],interior=dissip[0],
                            stress2=(norm(traction)+norm(op['tor']*swirl))*(H/R/1.e6)**2,
                            speed2=(norm(actual)+norm(swirl))*UNIT**2,error=err))
        for j,value in enumerate((op['geo']@b,op['height']@b,sheet)):
            y[:,j,use] = value.reshape(n,-1)
    return y,{k:np.stack([item[k] for item in columns],axis=1) for k in columns[0]}


def budget(data,i,lo,hi):
    result = {k:(v[i,lo-1:hi].max() if k=='error' else v[i,lo-1:hi].sum()) for k,v in data.items()}
    result.update(stress=result.pop('stress2')**.5,speed=result.pop('speed2')**.5)
    return result


def reports(y,work,meta):
    for i in range(len(y)):
        for lo,hi in [(1,24),(1,31),(1,1),(2,2),(3,8),(9,24),(25,31)]:
            yield dict(**meta,age=i*5,lo=lo,hi=hi,**budget(work,i,lo,hi))


def main():
    g = base.Thermal(48,1,L)
    stage = np.load(LAST/'vel.npy')[np.maximum(1,np.arange(0,251,5))]
    modern = velocities()
    archive,history,rows,end = {},[],[],[]
    def measure(r,x,therm,source,law,forcing,v,reference=None):
        meta = dict(source=source,law=law,forcing=forcing)
        y,work = evaluate(r,x,therm,law,v)
        rows.extend(reports(y,work,meta))
        end.append(dict(**meta,**score(y[0])))
        if reference is not None:
            rel = np.linalg.norm(y[0]-reference,axis=1)/np.linalg.norm(reference,axis=1)
            print(source,'endpoint relative',rel,flush=True)
            assert max(rel)<1.e-4
            archive[source] = y
            for i,fields in enumerate(y):
                n,h,s = fields
                history.append(dict(**meta,age=5*i,degree2=mf.spectrum(n,31)[2]**.5,
                                    geoid=mf.spectrum(n,31)[2:9].sum()**.5,
                                    depth=mf.spectrum(s/DRHO/1.e3,31)[1:25].sum()**.5))
        return y
    for code in CODES:
        for key in KEYS:
            source = code+'-'+key
            with np.load(path(code,key)) as f:
                x = f['x']
                cold = f['free']+f['upper']
                sheet = np.stack([thermal(g,a) for a in cold])
                p,t = f['p'],f['t']
            law = 'P' if key in ('P','full') else 'T'
            moving = key in ('full','dynamic')
            with np.load(dest(code,48,key)/'result.npz') as f:
                ref = f[key]
            y = measure(g.r,x,sheet,source,law,'stage' if moving else 'free',stage if moving else None,ref)
            if not moving:
                np.testing.assert_allclose(y[:,2],p if law=='P' else t,rtol=1.e-4,atol=.01)
                measure(g.r,x[:1],sheet[:1],source,law,'stage',stage[:1])
            else:
                measure(g.r,x[:1],sheet[:1],source,law,'free',None)
            for name,v in modern.items():
                measure(g.r,x[:1],sheet[:1],source,law,name,v[None])
            for limit in [8,16,24]:
                measure(g.r,x[:1],sheet[:1],source,law,'cut'+str(limit),stage[:1]*(D<=limit))
    for model in MODELS:
        z,fast,slow = observed(model)
        r = R-z*1000.
        # Use signed seismic densities. No observed phase temperature is
        # assumed for these independent load checks. Use the resistance law.
        for name,v in dict(free=None,stage=stage[0],**modern).items():
            measure(r,(fast+slow)[None],np.zeros((1,len(D))),'seismic-'+model,
                    'P',name,None if v is None else v[None])
    np.savez(OUT/'responses.npz',**archive)
    save(OUT/'work.csv',rows)
    save(OUT/'history.csv',history)
    save(OUT/'modern.csv',end)
    print('maximum work defect',max(r['error'] for r in rows))
    print('maximum basis defect',max(o['error'] for k in (g.r,r) for o in basis(tuple(k),'sh08')))


if __name__=='__main__':
    main()
