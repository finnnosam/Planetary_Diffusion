"""Project the unmerged control onto its degree 2 and 4 discrepancies."""
import numpy as np
from run233 import mf, OUT, save
from cohorts233 import unmerged
from budget232 import kernels, prod, R, L
from source232 import tomography


def main():
    p,m,b,z,age,inherited = unmerged('control')
    mid = (z>=1e6)&(z<1.7e6)
    p,m,b,z,age,inherited = (a[mid] for a in (p,m,b,z,age,inherited))
    r = mf.load_radii(R,300e3)
    k = kernels(tuple(r))[0]
    weight = m*mf.thermo_ratio((R-r)/1e3)[((z-300e3)//mf.LAYER_M).astype(int)]
    layer = ((z-300e3)//mf.LAYER_M).astype(int)
    x,y,u = p.T
    lon,lat = np.rad2deg(np.arctan2(y,x)),np.rad2deg(np.arcsin(u))
    rows,ages = [],[]
    for degree in (2,4):
        # For one degree the surface response is a scalar per source layer.
        w = weight*k.KH[degree,layer]/(3300*r[layer]**2)
        h = mf.point_alm(p,w,31)*(L==degree)
        for model in ('smean2','s40rts'):
            residual = h-tomography(model,False)['middle'][1]*(L==degree)
            a = w*mf.synthesis(residual,31,p)/(4*np.pi)
            np.testing.assert_allclose(a.sum(),prod(h,residual),rtol=1.e-8)
            a /= a.sum()
            def stats(j):
                return dict(degree=degree,model=model,share=a[j].sum(),mass_share=m[j].sum()/m.sum(),
                            crossing=np.average(age[j],weights=m[j]),burial=np.average(-b[j],weights=m[j]),
                            inherited=m[j&inherited].sum()/m[j].sum())
            for shift in (0,15):
                X = np.floor((lon-shift)/30)*30+shift
                X = (X+180)%360-180
                Y = np.floor((lat-shift)/30)*30+shift
                for west,south in np.unique(np.column_stack([X,Y]),axis=0):
                    select = (X==west)&(Y==south)
                    rows.append(dict(shift=shift,west=west,south=max(-90,south),north=min(90,south+30),
                                     **stats(select)))
            for lo in range(20,90,10):
                j = (age>=lo)&(age<lo+10)
                if j.any():
                    ages.append(dict(lo=lo,**stats(j)))
    save(OUT/'locations.csv',rows)
    save(OUT/'ages.csv',ages)


def regional():
    from budget232 import metrics, fields
    p,m,b,z,age,inherited = unmerged('control')
    lon = np.rad2deg(np.arctan2(p[:,1],p[:,0]))
    lat = np.rad2deg(np.arcsin(p[:,2]))
    j = (lon>=120)&(lon<150)&(lat>=30)&(lat<60)&(z>=1e6)&(z<1.7e6)
    with np.load(OUT/'control/000.npz') as d:
        r,x = d['radii'],d['loads']
    record = mf.SlabRecord()
    record.pos,record.mass,record.z = p[j],m[j],z[j]
    local = record.layer_loads(300e3,len(r),R,31,factor=mf.thermo_ratio((R-r)/1e3))
    results = []
    for label,k in zip(('open','partial'),kernels(tuple(r))):
        for name,u in [('all',x),('omit',x-local)]:
            n,h,_,_ = fields(k,u)
            results.append(dict(interface=label,test=name,**metrics(n,h.sum(0))))
    save(OUT/'sensitivity.csv',results)
    known = j&~inherited
    save(OUT/'east.csv',[dict(lo=t,kg=m[known&(age>=t)&(age<t+5)].sum(),
                              burial_kg=m[known&(-b>=t)&(-b<t+5)].sum())
                         for t in range(0,250,5)])


if __name__=='__main__':
    main()
    regional()
