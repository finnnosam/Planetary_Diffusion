"""Pure advection with identical snapped or original release points."""
from base271 import OUT, save, np, file, supply, R, sys
from matched271 import Euler, Markers, Events, DIP, pulse_stats, check, transport, CUT
from wall262 import LIMIT


def source(code):
    d = supply(code,500)
    lon = np.rad2deg(np.arctan2(d['pos'][:,1],d['pos'][:,0]))
    lat = np.rad2deg(np.arcsin(d['pos'][:,2]))
    take = (d['burial']==81)&(d['donor']==926)&(lon>=120)&(lon<140)&(lat>=35)&(lat<55)
    d = {k:v[take] for k,v in d.items()}
    e = Events(code,d)
    theta = 660.e3/np.tan(DIP)/R
    return np.floor(e.enter).astype(int),d['pos']*np.cos(theta)+d['direction']*np.sin(theta),d['mass']


def main(code):
    times,p,m = source(code)
    with np.load(file(code,'coupled')) as f:
        series = f['x']
    rows = []
    for n,nz in ((32,52),(32,104),(48,52)):
        cell = Euler(n,nz)
        g = cell.g
        i,j = g.bin(p)
        a = (i+.5)*g.delta
        snapped = np.column_stack([np.sin(a)*np.cos(j*g.delta),np.sin(a)*np.sin(j*g.delta),np.cos(a)])
        z0 = R-.5*(g.faces[g.layer]+g.faces[g.layer+1])
        s = Markers(271)
        s.g = g.g
        exported = 0.
        for t in range(times.max(),-1,-1):
            k,alpha = divmod(t+.5,5.)
            k = int(k)
            x = (1-alpha/5)*series[k]+alpha/5*series[k+1]
            add = times==t
            if s.m.size:
                q = g.flow(x)
                rate,defect = check(q,g.volume)
                assert defect<1.e-10
                sub = max(1,int(np.ceil(rate/.45)))
                for _ in range(sub):
                    exported += transport(cell.tag,g.volume,q,1./sub)[0]
                s.p,s.z = s.g.advect(x,s.p,s.z,np.ones(len(s.m)))
            np.add.at(cell.tag[g.layer],(i[add],j[add]),m[add]/g.volume[g.layer,i[add],0])
            s.p = np.concatenate([s.p,snapped[add]])
            s.z = np.r_[s.z,np.full(add.sum(),z0)]
            s.m = np.r_[s.m,m[add]]
            s.tag = np.ones(len(s.m),bool)
            np.testing.assert_allclose((cell.tag*g.volume).sum()+exported,s.m.sum(),rtol=1.e-10)
            assert s.z.min()>=CUT and s.z.max()<LIMIT
            if t%5==0:
                for kind,v in [('cells',cell),('snapped',s)]:
                    rows.append(dict(ma=t,n=n,nz=nz,kind=kind,
                                     lost=exported/s.m.sum() if kind=='cells' else 0.,**pulse_stats(v)))
    for sub in (1,2):
        s = Markers(271)
        for t in range(times.max(),-1,-1):
            k,alpha = divmod(t+.5,5.)
            k = int(k)
            x = (1-alpha/5)*series[k]+alpha/5*series[k+1]
            if len(s.m):
                for _ in range(sub):
                    s.p,s.z = s.g.advect(x,s.p,s.z,np.full(len(s.m),1./sub))
            add = times==t
            s.p = np.concatenate([s.p,p[add]])
            s.z = np.r_[s.z,np.full(add.sum(),660.e3)]
            s.m = np.r_[s.m,m[add]]
            s.tag = np.ones(len(s.m),bool)
            assert s.z.min()>=CUT and s.z.max()<LIMIT
            if t%5==0:
                rows.append(dict(ma=t,n=0,nz=0,kind=f'original{sub}',lost=0.,**pulse_stats(s)))
    save(OUT/f'{code}-pure.csv',rows)


if __name__=='__main__':
    main(sys.argv[1])
