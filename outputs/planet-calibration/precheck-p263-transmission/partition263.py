"""Compare changes in the Atlantic column and in global gravity on one common operator."""
from variants263 import NAMES,directory
from common263 import (CODES,PRIOR,inputs,grid,save,np,mf,OUT,atl,prod)
from parcels244 import transport
from score262 import columns
from budget232 import geoids


def analyze(code,name,file,parts,credits):
    n = int(file.stem.split('-')[3])
    g = grid(n,'open')
    meta = dict(code=code,name=name,n=n)
    with np.load(file) as f:
        p,z,ids,peak,live,hp,hz,hm = [f[k] for k in ('pos','z','ids','maximum','live','hp','hz','hm')]
        x = f['x'][0]
    with np.load(PRIOR/file.name) as f:
        original = f['x'][0]
    d = inputs(code)
    entry,_ = transport({k:v[ids] for k,v in d.items()})
    m = live*d['mass'][ids]
    far = (d['donor'][ids]==902)&(d['host'][ids]==101)
    deep = (z>=1700.e3)&(z<2500.e3)
    returned = peak>=2500.e3
    heating = (hz>=1700.e3)&(hz<2500.e3)
    dz = g.z/1.e3
    inside = atl(entry)
    total = np.zeros_like(x)
    def report(label,pos,depth,mass):
        load = g.loads(pos,depth,mass)
        total[:] += load
        a = columns(dz,load)['atl']
        bg = load[:,0].real.sum()/np.sqrt(4*np.pi)/1.e6
        parts.append(dict(**meta,group=label,atl=a,mean=bg,absolute=a+bg,
                          kg=mass[atl(pos)].sum()/1.e19))
    report('heat',hp[heating],hz[heating],-hm[heating])
    for label,who in [('far',far),('other',~far)]:
        for status,match in [('first',~returned),('return',returned)]:
            for loc,keep in [('inside',inside),('outside',~inside)]:
                use = deep&who&match&keep
                report(label+'_'+status+'_'+loc,p[use],z[use],m[use])
    band = (dz>=1700)&(dz<2500)
    np.testing.assert_allclose(total,x*band[:,None],atol=.001,rtol=1.e-7)
    np.testing.assert_allclose(sum(a['atl'] for a in parts[-9:]),columns(dz,x)['atl'],atol=1.e-7)
    nu,nv = g.k.geoid(original),g.k.geoid(x)
    row = dict(**meta)
    for key,ref in geoids():
        grad = (2*ref-nu-nv)/prod(ref,ref)
        bins = np.searchsorted([660,1700,2500],dz,side='right')
        delta = []
        for j,label in enumerate(('upper','middle','deep','base')):
            inc = g.k.geoid((x-original)*(bins==j)[:,None])
            delta.append(prod(inc,grad))
            row[key+'_'+label] = delta[-1]
        np.testing.assert_allclose(sum(delta),(prod(ref-nu,ref-nu)-prod(ref-nv,ref-nv))/prod(ref,ref),atol=1.e-8)
    credits.append(row)


def main():
    parts,credits = [],[]
    for name in NAMES:
        folder = directory(name) if name!='sh08' else PRIOR
        for code in CODES:
            for file in sorted(folder.glob(code+'-limited-262-*-*-2048-open.npz')):
                analyze(code,name,file,parts,credits)
    save(OUT/'parts.csv',parts)
    save(OUT/'credits.csv',credits)
    summary = []
    for meta in credits:
        key = {k:meta[k] for k in ('code','name','n')}
        rows = [r for r in parts if all(r[k]==v for k,v in key.items())]
        row = dict(**key)
        for field in ('atl','kg','mean'):
            for kind in ('heat','first','return','far_return_outside','far_first_outside','far_first_inside','all'):
                row[kind+'_'+field] = sum(r[field] for r in rows if kind in r['group'] or kind=='all')
        summary.append(row)
    save(OUT/'balance.csv',summary)


if __name__=='__main__':
    main()
