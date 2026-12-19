"""Attribute trench sampling contrasts without changing a single mantle load."""
from base273 import (OUT, PREV, np, mf, coords, read, save, reference, union, samples,
                     fields, STAGES, DEPTH, CUTOFF)

GROUPS = {'Farallon':[902], 'Izanagi':[926], 'Phoenix':[919,904], 'Okhotsk':[380],
          'Tethys':[501,505,525,528,529,530,531,534,53401,715,787,789], 'Other':[]}
FOCUS = ['smean2','s40rts','local-superbee-56','earth-superbee-56']


def groups(donor):
    g = np.full(len(donor),'Other',dtype='U12')
    for label,ids in GROUPS.items():
        g[np.isin(donor,ids)] = label
    return g


def prepare(data):
    lon,lat = coords(data['p'])
    cell,j = np.unique(np.floor(np.column_stack([data['t'],lon,lat])),axis=0,return_inverse=True)
    lon,lat = np.radians(cell[:,1:].T+.5)
    cos = np.cos(lat)
    xyz = np.column_stack([cos*np.cos(lon),cos*np.sin(lon),np.sin(lat)])
    return j.ravel(),cos,xyz


def weights(d,j,cos,keep,mode):
    length = d['length']*keep
    if mode=='cells':
        total = np.bincount(j,length)[j]
        a = length*cos[j]/np.where(total>0,total,1.)
    elif mode=='length':
        a = length
    else:
        a = length*d['speed']
    sums = np.bincount(d['t'].astype(int),a)[d['t'].astype(int)]
    assert np.all(sums>0)
    return a/sums


def contrast(data,w,values,lo,hi,old,young):
    scale = np.isin(data['t'],old)/len(old)-np.isin(data['t'],young)/len(young)
    z = (DEPTH>=lo)&(DEPTH<=hi)
    mean = values[:,z,:].mean(1)
    return (scale*w)*mean


def record(data,keys,a,label,out):
    j,cos,xyz = prepare(data)
    # Compute each spectral coefficient once per cell, then index by segment.
    import ducc0
    theta = np.arccos(xyz[:,2])
    phi = np.arctan2(xyz[:,1],xyz[:,0])%(2*np.pi)
    loc = np.column_stack([theta,phi])
    v = np.stack([ducc0.sht.experimental.synthesis_general(
        alm=b[None],spin=0,lmax=8,loc=loc,epsilon=1.e-10,nthreads=1)[0]
        for b in a[:,:,mf.alm_l(31)<=8].reshape(-1,45)])
    v = v.reshape(len(keys),len(DEPTH),-1)[:,:,j]
    g = groups(data['donor'])
    times = data['t']
    dates = np.unique(times).astype(int)
    active = data['speed']>CUTOFF
    modes = ['cells','length','swept'] if label!='repaired' else ['cells']
    if label=='M19':
        modes += ['supported','knownCells']
    for mode in modes:
        use = active.copy()
        if mode in ('supported','knownCells'):
            use &= np.isfinite(data['age'])
        cellmode = 'cells' if mode=='knownCells' else mode
        w = weights(data,j,cos,use,cellmode)
        meta = dict(model=label,mode=mode)
        for omit in ['none',*GROUPS] if mode=='cells' else ['none']:
            u = w if omit=='none' else weights(data,j,cos,use&(g!=omit),cellmode)
            mat = np.stack([v[:,:,times==t]@u[times==t] for t in dates],axis=-1)
            if omit=='none':
                full = mat
                if mode=='cells' and label=='M19':
                    old = read(PREV/'time-depth.csv')
                    for key,y in zip(keys,mat):
                        expected = [float(r['value']) for r in old if r['name']==key
                                    and r['omit']=='False' and float(r['minimum'])>0]
                        np.testing.assert_allclose(y.T.ravel(),expected,atol=2.e-8)
            for name,(lo,hi,early,late) in STAGES.items():
                values = mat[:,(DEPTH>=lo)&(DEPTH<=hi)]
                curve = values.mean(1)
                common = dates<=190
                peak = np.median(dates[common][values[:,:,common].argmax(2)],axis=1)
                diff = curve[:,np.isin(dates,early)].mean(1)-curve[:,np.isin(dates,late)].mean(1)
                for key,age,delta,line in zip(keys,peak,diff,curve):
                    head = dict(**meta,omit=omit,band=name,field=key)
                    out['peaks'].append(dict(**head,peak=age,delta=delta))
                    if key in FOCUS and mode=='cells':
                        out['curves'].extend(dict(**head,t=t,value=y) for t,y in zip(dates,line))
        for name,args in STAGES.items():
            c = contrast(data,w,v,*args)
            by = np.stack([c[:,g==k].sum(1) for k in GROUPS])
            lo,hi,early,late = args
            curve = full[:,(DEPTH>=lo)&(DEPTH<=hi)].mean(1)
            delta = curve[:,np.isin(dates,early)].mean(1)-curve[:,np.isin(dates,late)].mean(1)
            np.testing.assert_allclose(by.sum(0),delta,atol=1.e-10)
            for group,r in zip(GROUPS,by):
                out['shares'].append(dict(**meta,band=name,group=group,**dict(zip(keys,r))))
            if mode=='cells' and label=='M19':
                pairs(data,c,g,w,early+late,name,keys,out)


def pairs(d,c,g,w,dates,band,keys,out):
    lon,lat = coords(d['p'])
    pairs = np.stack([d[k] for k in ('t','donor','host')],axis=1).astype(int)
    active = np.isin(d['t'],dates)&(w>0)
    for t,k,h in np.unique(pairs[active],axis=0):
        i = active&(d['t']==t)&(d['donor']==k)&(d['host']==h)
        length = d['length'][i]
        area = length*d['speed'][i]
        ages = d['age'][i]
        known = np.isfinite(ages)
        x,y = np.average(d['p'][i,:2],axis=0,weights=length)
        row = dict(band=band,t=t,group=g[i][0],donor=k,host=h,km=length.sum(),km2=area.sum(),
                   relative=w[i].sum(),known=area[known].sum()/area.sum(),
                   age=np.average(ages[known],weights=area[known]) if known.any() else '',
                   speed=area.sum()/length.sum(),lon=np.degrees(np.arctan2(y,x)),
                   south=lat[i].min(),north=lat[i].max())
        out['pairs'].append(dict(**row,**dict(zip(keys,c[:,i].sum(1)))))


if __name__=='__main__':
    keys,a = fields()
    base = reference()
    out = {k:[] for k in ('peaks','shares','pairs','curves')}
    for label in ['M19','repaired','M22','M22-aligned','S12','S12-aligned']:
        data = base if label=='M19' else union(base) if label=='repaired' else samples(OUT/f'{label}.npz')
        print(label,len(data['t']),flush=True)
        record(data,keys,a,label,out)
    for k,rows in out.items():
        save(OUT/f'{k}.csv',rows)
