"""Follow slab thermal excess through 660 km, before the first lower mantle merge."""
import numpy as np
from run233 import OUT, save, mf, lower_mantle_depth
from compare233 import ARMS
from budget232 import R, rms, prod, kernels, L
from fixed230 import _SINK_T, _SINK_Z, _SINK_V, _SINK_SLOPE


def clock(z):
    i = np.searchsorted(_SINK_Z,z,side='right')-1
    dz = z-_SINK_Z[i]
    a = np.r_[_SINK_SLOPE,0.][i]
    return _SINK_T[i]+np.divide(np.log1p(a*dz/_SINK_V[i]),a,out=dz/_SINK_V[i],where=a!=0)


def unmerged(arm):
    with np.load(OUT/arm/'085.npz') as d:
        lower = d['z']>=mf.Z_660_M
        old = d['z'][lower]
        with np.load(OUT/arm/'crossings.npz') as f:
            arrival,mass,born,speed,x,y,z = f['flow'].T
        p = np.vstack((np.stack([x,y,z],axis=1),d['pos'][lower]))
        mass = np.r_[mass,d['mass'][lower]]
        born = np.r_[born,d['born'][lower]]
        start = np.r_[np.full(len(arrival),mf.Z_660_M),old]
        years = np.r_[arrival,np.full(len(old),85.)]*1e6
        # Before the 85 Ma branch the existing parcels all used 12 mm/yr.
        age = np.r_[arrival,85.+(old-mf.Z_660_M)/12e3]
        inherited = np.arange(len(age))>=len(arrival)
        assert (arrival>=0).all() and (speed>0).all()
        if arm=='profile':
            end = lower_mantle_depth(start,years)
            np.testing.assert_allclose(clock(end)-clock(start),years,atol=1.e-6)
        else:
            end = start+.012*years
    return p,mass,born,end,age,inherited


def main():
    rows,inventory,summary = [],[],[]
    for arm in ARMS:
        p,mass,born,end,age,inherited = unmerged(arm)
        with np.load(OUT/arm/'000.npz') as d:
            loads,r = d['loads'],d['radii']
            live_z,live_mass = d['z'],d['mass']
        z = R-r
        k = kernels(tuple(r))[0]
        factor = mf.thermo_ratio(z/1000)
        def field(u):
            return (k.KH[L].T*u/3300)[(z>=1e6)&(z<1.7e6)].sum(0)
        def build(select):
            record = mf.SlabRecord()
            record.z,record.pos,record.mass = end[select],p[select],mass[select]
            return record.layer_loads(300e3,len(r),R,31,factor=factor)
        for low,high in [(500,650),(700,850),(660,1000),(1000,1300),(1300,1700),
                         (1000,1700),(1700,2850),(660,2850)]:
            j = (live_z>=low*1000)&(live_z<high*1000)
            take = (end>=low*1000)&(end<high*1000)
            inventory.append(dict(arm=arm,lo=low,hi=high,actual=live_mass[j].sum(),
                                  unmerged=mass[take].sum() if low>=660 else None,
                                  inherited=mass[take&inherited].sum() if low>=660 else None))
        mid = (end>=1e6)&(end<1.7e6)
        combined = field(build(mid))
        actual = field(loads)
        for i,j in [(1,31),(2,2),(4,4)]:
            summary.append(dict(arm=arm,lo=i,hi=j,actual=rms(actual,i,j),
                                vertical_unmerged=rms(combined,i,j),difference=rms(actual-combined,i,j),
                                pattern=prod(actual,combined,i,j)/rms(actual,i,j)/rms(combined,i,j)))
        parts = []
        for lo,hi in [(0,30),(30,40),(40,50),(50,60),(60,70),(70,80),(80,85),(85,np.inf)]:
            select = mid&(age>=lo)&(age<hi)
            if not select.any():
                continue
            comp = field(build(select))
            parts.append(comp)
            w = mass[select]
            def frac(l):
                return prod(comp,combined,l,l)/prod(combined,combined,l,l)
            rows.append(dict(arm=arm,lo=lo,hi=hi,count=select.sum(),kg=w.sum(),share=w.sum()/mass[mid].sum(),
                             since_burial=np.average(-born[select],weights=w),
                             mean_km=np.average(end[select],weights=w)/1e3,
                             deg2_share=frac(2),deg4_share=frac(4)))
        np.testing.assert_allclose(sum(parts),combined,atol=1.e-6)
    save(OUT/'inventory.csv',inventory)
    save(OUT/'cohorts.csv',rows)
    save(OUT/'merging.csv',summary)


if __name__=='__main__':
    main()
