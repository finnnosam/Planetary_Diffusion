"""Project old cold loads at entry to test how the latitude signal enters gravity."""
from history268 import OUT,CODES,CASES,file,read,save,np,supply,Smooth,Study,R,J,rms
from area267 import mf
from modern268 import select
from audit265 import prod


def boundaries(a):
    fields = dict(a.obs)
    for code in CODES:
        with np.load(file(code,'smooth')) as f:
            fields[code] = f['x'][0]
    rows = []
    for label,x in fields.items():
        for rho in [None,2270.,3300.]:
            y = a.g.k.geoid(x,self_grav=rho is not None,rho_top=rho)
            row = dict(code=label,contrast=rho or 'off',zonal=y[J].real/np.sqrt(4*np.pi))
            for key,ref in a.refs.items():
                row[key] = 1-prod(y-ref,y-ref)/prod(ref,ref)
            if rho is None:
                np.testing.assert_allclose(row['chambat'],a.score(x)['chambat'])
            rows.append(row)
    save(OUT/'boundaries.csv',rows)


def layers(a,x,case,code,rows):
    k = a.g.k.geoid_kernels()[0][2]
    norm = np.sqrt(4*np.pi)
    jumps, = np.flatnonzero(np.diff(np.sign(k)))
    assert np.all(a.flow>0)
    cuts = [300,650,a.g.z[jumps+1]/1000-25,1700,2500,2891]
    terms = []
    for lo,hi in zip(cuts,cuts[1:]):
        j = (a.g.z>=lo*1000)&(a.g.z<hi*1000)
        contribution = k[j]@x[j,J].real/norm
        terms.append(contribution)
        rows.append(dict(code=code,case=case,top=lo,bottom=hi,flow=a.flow[j]@x[j,J].real,
                         zonal=contribution,first=a.g.z[j][0]/1000,last=a.g.z[j][-1]/1000,
                         firstKernel=k[j][0],lastKernel=k[j][-1]))
    np.testing.assert_allclose(sum(terms),a.g.k.geoid(x)[J].real/norm,atol=1.e-9)


def project(a,g,d,code,case,rows,depth):
    with np.load(file(code,case)) as f:
        ids,p,z,live,peak = [f[k] for k in ('ids','pos','z','live','maximum')]
        x = f['x'][0]
    take = (d['burial'][ids]>=250)&(peak>0)&(live>0)
    layers(a,x,case,code,depth)
    ids,p,z,live = [v[take] for v in (ids,p,z,live)]
    rec = mf.SlabRecord()
    angle = 660.e3*rec.cd/(R*rec.sd)
    entry = d['pos'][ids]*np.cos(angle)+d['direction'][ids]*np.sin(angle)
    m = live*d['mass'][ids]
    change = g.loads(entry,z,m)-g.loads(p,z,m)
    origin, = [r for r in read(OUT/'origin.csv') if r['group']=='pre250' and r['source']=='all'
               and r['code']==code and r['case']==case]
    middle = select(g,'middle')
    low = (g.z>=1700.e3)[:,None]
    np.testing.assert_allclose(a.flow@(change*middle)[:,J].real,
                               float(origin['entry'])-float(origin['now']),atol=1.e-6)
    for band,use in [('original',False),('middle',middle),('lower',low),('all',True)]:
        for mode in (['same'] if band=='original' else ['zonal','direction']):
            delta = change*use
            if mode=='zonal':
                delta[:,np.arange(delta.shape[1])!=J] = 0.
            y = x+delta
            row = dict(code=code,case=case,band=band,mode=mode,**a.score(y))
            for label,obs in a.obs.items():
                for key,mask,width in [('mid',middle,1050.e3),('low',low,1191.e3)]:
                    row[label+'_'+key] = rms(((y-obs)*mask).sum(0)/width)
            rows.append(row)


def main():
    a,g,rows = Study(),Smooth(),[]
    boundaries(a)
    depth = []
    for label,y in a.obs.items():
        layers(a,y,'seismic',label,depth)
    for label,y in a.refs.items():
        print(label,y[J].real/np.sqrt(4*np.pi))
    for code in CODES:
        d = supply(code,500)
        for case in CASES:
            project(a,g,d,code,case,rows,depth)
    save(OUT/'effect.csv',rows)
    save(OUT/'layers.csv',depth)


if __name__=='__main__':
    main()
