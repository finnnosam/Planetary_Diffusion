"""Velocity-only power versus the resolution of a reconstructed plate boundary."""
import numpy as np
import ducc0
from outer259 import setup
from audit259 import LAST,OUT,R,UNIT,save,mf,base,L,TW,H
from work259 import operators
from states259 import read
from run258 import BEFORE
from motion258 import ROOT,forced,CubeSphere
from match244 import data,select


def projection(g,t,limit):
    folder = ROOT/'stages'
    labels,rot,_ = forced.load_stage(folder,t,g)
    ids = sorted(rot)
    v = np.cross(np.array([rot[i] for i in ids])[np.searchsorted(ids,labels)],g.xyz)*R/1000
    with np.load(folder/f'{t:03}.npz') as f:
        take = np.isfinite(f['velocity']).all(1)
        v[f['network'][take]] = f['velocity'][take]
    loc = mf.fields.node_loc(g.xyz)
    a = np.array([(v*b).sum(1) for b in mf._tangent_basis(loc)])
    x = ducc0.sht.experimental.adjoint_synthesis_general(
        map=a*(g.area/R**2),spin=1,lmax=limit,loc=loc,epsilon=1.e-10,nthreads=1)
    d = mf.alm_l(limit)
    out = x/np.sqrt(np.maximum(1,d*(d+1)))/UNIT
    np.testing.assert_allclose(out[:,d<=31],np.load(LAST/'vel.npy')[t],atol=1.e-19)
    return out


def points():
    site, = [r for r in read(BEFORE/'sites.csv') if r['lo']=='100' and r['clock']=='stage'
             and r['group']=='atlantic']
    lon,lat = np.radians([float(site[k]) for k in ('lon','lat')])
    pos = np.array([np.cos(lon)*np.cos(lat),np.sin(lon)*np.cos(lat),np.sin(lat)])
    ref = data('earth')
    take = np.flatnonzero(select(ref,(902,101))&(ref['burial']==112))
    j = take[(ref['pos'][take]@pos).argmax()]
    p,h = ref['pos'][j],ref['direction'][j]
    d = np.array([-1.,1.])[:,None]*100000/R
    return np.cos(d)*p+np.sin(d)*h,np.cos(d)*h-np.sin(d)*p


def main():
    setup()
    g = CubeSphere(217)
    grid = base.Thermal(48,1,L)
    top = 95
    pts,normal = points()
    d = mf.alm_l(top)
    w = np.where(mf.alm_m(top)==0,1.,2.)*d*(d+1)
    vel = {age:projection(g,age,top) for age in (1,80,112)}
    rows = []
    for profile in ('sh08','continuation'):
        # Unit surface velocity, no transition mass or other loads.
        impedance = np.zeros((2,top+1))
        for l in range(1,top+1):
            op = operators(grid.r,l,profile)
            impedance[:,l] = [1/op['v'][-1],op['tor']]
        for age,v in vel.items():
            for degree in (24,31,63,95):
                a = v*(d<=degree)
                speed = np.sqrt((w*abs(a)**2).sum()/(4*np.pi))*UNIT
                pol,tor = (w*abs(a)**2*impedance[:,d]).sum(1)*R*H/TW
                closure = ''
                if age==112:
                    vec = mf.gradient(a[0],top,pts)+np.cross(pts,mf.gradient(a[1],top,pts))
                    closure = -np.diff((vec*normal).sum(1))[0]*UNIT
                    if degree<=31:
                        old = read(LAST/'trench.csv')[1]
                        np.testing.assert_allclose(closure,float(old['degree'+str(degree)]),rtol=1.e-7)
                rows.append(dict(profile=profile,age=age,degree=degree,speed=speed,
                                 closure=closure,pol=pol,tor=tor,total=pol+tor))
    save(OUT/'resolution.csv',rows)


if __name__=='__main__':
    main()
