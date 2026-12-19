"""Time, burial, position and depth of middle-mantle loads. Weights are thermal masses."""
from common263 import (CODES,OUT,Compare,path,np,inputs,points,in_box,BOXES,mf,W,SCALES,BANDS,save)
from paths263 import CUT


def tags(d):
    pair = (d['donor']==902)&(d['host']==101)
    return dict(all=d['mass']>0,far=pair,other=~pair)


def contribution(c,code,out,groups,ages):
    d = inputs(code)
    m,t = d['mass'],d['burial']
    with np.load(OUT/(code+'-force.npz')) as f:
        effect = f['total']
        for i,lo in enumerate(range(0,200,50)):
            out.append(dict(code=code,lo=lo,net=f['expected'][i],injected=f['heat'][i],
                            upper=f['force_layer'][i,0],lower=f['force_layer'][i,1]))
    with np.load(OUT/(code+'.npz')) as f:
        res,n = f['res'][:,1:3].sum(1),f['entered']
    z = np.zeros_like(m)
    peak = np.zeros_like(m)
    with np.load(path(code)) as f:
        z[f['ids']] = f['z']/1.e3
        peak[f['ids']] = f['maximum']/1.e3
    for i in (-1,0,1,2,3):
        e = effect.sum(0) if i<0 else effect[i]
        for label,mask in tags(d).items():
            for lo in (-1,*range(0,250,25)):
                take = mask.copy()
                if lo>=0:
                    take &= (t>=lo)&(t<lo+25)
                if not take.any():
                    continue
                w = np.maximum(e[take],0.)
                def avg(a):
                    return np.average(a[take],weights=w) if w.sum() else 0.
                area = d['area'][take].sum()
                groups.append(dict(code=code,epoch=50*i,group=label,lo=lo,km=e[take].sum(),
                   positive=w.sum(),supply=m[take].sum()/1.e18,area=area/1.e12,
                   per_area=m[take].sum()/area/1.e6,age=avg(d['age']),rate=avg(d['speed'])*1000,
                   birth=avg(t),res=avg(res),repeated=avg(n>=2),depth=avg(z),
                   passed=avg(peak>=2500),returned=avg((peak>=2500)&(z<2500)&(z>=1700))))
        pair = 10000*d['donor'].astype(int)+d['host'].astype(int)
        for label in np.unique(pair):
            k = pair==label
            if abs(e[k].sum())>.01:
                ages.append(dict(code=code,epoch=50*i,pair=int(label),km=e[k].sum()))


def columns(c,code,rows):
    d = inputs(code)
    with np.load(path(code)) as f:
        p,z,ids,live,hp,hz,hm = [f[k] for k in ('pos','z','ids','live','hp','hz','hm')]
    with np.load(OUT/(code+'.npz')) as f:
        res = f['res'][ids]
        n = f['entered'][ids]
    m = live*d['mass'][ids]
    birth = d['burial'][ids]
    pts,area = points(90)
    mask = in_box(pts,BOXES['carib'])
    adj = mf.point_alm(pts[mask],area[mask]/area[mask].sum(),31)*W*SCALES['long']/1.e6
    g = c.g
    for band in ('middle','shallow','lower','deep','base'):
        lo,hi = BANDS[band]
        take = (z>=CUT)&(g.z[g.index(np.maximum(CUT,z))]>=lo*1000)&(g.z[g.index(np.maximum(CUT,z))]<hi*1000)
        pool = take&in_box(p,BOXES['carib'])
        def field(pos,dep,mass):
            layer = g.index(dep)
            weight = mass*g.factor[layer]/g.r[layer]**2
            weight *= np.minimum(1.,(2891.e3-dep)/(.5*g.width))
            return weight*mf.synthesis(adj/W,31,pos)
        hj = g.z[g.index(hz)]/1.e3
        use = (hj>=lo)&(hj<hi)
        hot = field(hp[use],hz[use],-hm[use]).sum()
        delta = np.zeros_like(m)
        delta[take] = field(p[take],z[take],m[take])
        np.testing.assert_allclose(delta.sum()+hot,np.vdot(adj,c.load(code,band).sum(0)).real,atol=1.e-7)
        for group,tag in tags(d).items():
            for a in (-1,*range(0,250,25)):
                match = tag[ids]
                if a>=0:
                    match = match&(birth>=a)&(birth<a+25)
                w = m[pool&match]
                def avg(x):
                    return np.average(x[pool&match],weights=w) if w.sum() else 0.
                rows.append(dict(code=code,band=band,group=group,lo=a,cold=delta[match].sum(),
                                 hot=hot if group=='all' and a==-1 else 0.,kg=w.sum(),birth=avg(birth),
                                 mid=avg(res[:,1:3].sum(1)),lower=avg(res[:,2]),repeat=avg(n>=2),
                                 age=avg(d['age'][ids]),rate=avg(d['speed'][ids])*1000))


if __name__=='__main__':
    c = Compare()
    out,groups,ages,rows = [],[],[],[]
    for code in CODES:
        contribution(c,code,out,groups,ages)
        columns(c,code,rows)
    for name,table in dict(forcing=out,groups=groups,pairs=ages,inventory=rows).items():
        save(OUT/(name+'.csv'),table)
