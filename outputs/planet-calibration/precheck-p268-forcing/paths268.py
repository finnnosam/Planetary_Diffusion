"""Signed motion along the release-to-present chord of surviving old returns."""
from history268 import OUT,CASES,CODES,sys,file,save,np,supply,Smooth,R,DEGREES
from area267 import mf, D
from paths267 import inside
from influence268 import functional,inner,direct,parcels
from identity268 import identity


def paths(code,case,d):
    path = file(code,case)
    old = d['burial']>=250
    only_old = case=='smooth'
    suffix = '-traces.npy' if only_old else '-all.npy'
    tr = np.load(path.parent/(code+suffix),mmap_mode='r')
    heat = np.load(path.parent/(code+'-heat.npy'),mmap_mode='r')
    index = np.cumsum(old)-1 if only_old else np.arange(len(old))
    with np.load(path) as f:
        ids,p,z,live,peak = [f[k] for k in ('ids','pos','z','live','maximum')]
        x = f['x'][::2]
    take = old[ids]&(z>=1700.e3)&(z<2500.e3)&(peak>=2500.e3)&(live>0)
    take &= inside('pacific',p)|inside('africa',p)
    ids,p,z,live = [v[take] for v in (ids,p,z,live)]
    m = live*d['mass'][ids]
    points = tr[:,index[ids]].astype(float)
    np.testing.assert_allclose(points[0,:,:3],p,atol=1.e-7)
    np.testing.assert_allclose(points[0,:,3],z,atol=.2)
    pos,dep = points[:,:,:3],points[:,:,3]
    pos /= np.linalg.norm(pos,axis=2)[:,:,None]
    rec = mf.SlabRecord()
    if not only_old:
        # These pre-250 Ma labels have no confirmation delay.
        released = (d['burial'][ids]-10*np.arange(len(x))[:,None])*1.e6*d['speed'][ids]*rec.sd>=660.e3
        pos[~released] = np.nan
        dep[~released] = np.nan
    t = 660.e3*rec.cd/(R*rec.sd)
    entry = d['pos'][ids]*np.cos(t)+d['direction'][ids]*np.sin(t)
    chord = p-entry
    length = np.linalg.norm(chord,axis=1)
    axis = chord*((R-z)*.001/length)[:,None]
    return x,heat,tr,p,m,axis,entry,pos,dep


def source(tr,i,case,d):
    # Reinsert attached old slabs missing from the pass 267 released-only traces.
    old = d['burial']>=250
    idx = np.flatnonzero(old) if case=='smooth' else np.arange(len(old))
    row = tr[i]
    use = np.isfinite(row[:,3])&(row[:,3]>550.e3)&(row[:,3]<1800.e3)&(row[:,4]>0.)
    ids = idx[use]
    p,z = row[use,:3].astype(float),row[use,3].astype(float)
    p /= np.linalg.norm(p,axis=1)[:,None]
    m = row[use,4]*d['mass'][ids]
    if case=='smooth':
        rec = mf.SlabRecord()
        depth = (d['burial'][idx]-10*i)*1.e6*d['speed'][idx]*rec.sd
        add = (~np.isfinite(row[:,3]))&(depth>550.e3)&(depth<660.e3)
        j = idx[add]
        angle = (depth[add]*rec.cd/(R*rec.sd))[:,None]
        attached = d['pos'][j]*np.cos(angle)+d['direction'][j]*np.sin(angle)
        p = np.concatenate((p,attached))
        ids,z,m = np.r_[ids,j],np.r_[z,depth[add]],np.r_[m,d['mass'][j]]
    return ids,p,z,m


def weights(p,dep,entry,axis,w,step):
    h = dep[::step]
    valid = np.isfinite(h)
    assert not ((~valid[:-1])&valid[1:]).any()
    path = np.where(valid[:,:,None],p[::step],entry[None])
    path = np.concatenate([path,entry[None]])
    advance = np.einsum('ijk,jk->ij',-np.diff(path,axis=0),axis)
    depth = np.vstack([np.where(valid,h,660.e3),np.full(len(w),660.e3)])
    low = .5*(depth[1:]+depth[:-1])>=2500.e3
    travel = advance.sum(0)@w
    base = (advance*low).sum(0)@w
    # Each interval contributes half its duration to each endpoint.
    a = np.zeros_like(dep)
    a[:-step:step] += low[:-1]
    a[step::step] += low[:-1]
    assert not np.any(a[~np.isfinite(dep)])
    return travel,base,a*(step*5.e6)*w


def measure(code,case):
    g = Smooth()
    d = supply(code,500)
    x,heat,tr,p,m,axis,entry,pos,dep = paths(code,case,d)
    middle = ((g.z>=650.e3)&(g.z<1700.e3))[:,None]
    old = d['burial']>=250
    donor,host = identity(d)
    pair = np.column_stack([donor,host])
    rows,parts,history = [],[],[]
    for region in ('pacific','africa'):
        w = m*inside(region,p)
        kg = w.sum()
        w /= kg
        for step in (1,2):
            key = dict(code=code,case=case,region=region,step=step*10)
            travel,base,duration = weights(pos,dep,entry,axis,w,step)
            record = dict(**key,kg=kg,travel=travel,base=base)
            total = np.zeros(len(old))
            maxerr = 0.
            detail = []
            for i in range(0,len(x),step):
                use = duration[i]>0
                if not use.any():
                    continue
                a,b,c = pos[i,use],dep[i,use],axis[use]*duration[i,use,None]
                f = functional(g,a,b,c)
                predicted = inner(f,x[i])
                np.testing.assert_allclose(predicted,direct(g,x[i],a,b,c),atol=1.e-6,rtol=1.e-9)
                q = f*middle
                hot = inner(q,heat[i])
                cold = inner(q,x[i]-heat[i])
                ids,xyz,z,amt = source(tr,i,case,d)
                value = parcels(g,q,xyz,z,amt)
                total[ids] += value
                before = value[old[ids]].sum()
                if case!='smooth' or i>=25:
                    maxerr = max(maxerr,abs(cold-value.sum()))
                recent = (d['burial'][ids]-i*10)<50
                detail.append(dict(**key,age=i*10,predicted=predicted,warm=hot,cold=cold,
                                   older=before,younger=cold-before,young50=value[recent].sum(),
                                   degree2=inner(q*(D==2),x[i]),long=inner(q*DEGREES,x[i]),
                                   upper=inner(f*(g.z<650.e3)[:,None],x[i]),
                                   deep=inner(f*((g.z>=1700.e3)&(g.z<2500.e3))[:,None],x[i]),
                                   bottom=inner(f*(g.z>=2500.e3)[:,None],x[i])))
            assert maxerr<.001,maxerr
            history.extend(detail)
            for label in list(detail[0])[len(key)+1:]:
                record[label] = sum(r[label] for r in detail)
            record['young50'] = '' if case=='smooth' else record['young50']
            record['maxerr'] = maxerr
            np.testing.assert_allclose(record['predicted'],sum(record[k] for k in
                                       ('warm','cold','upper','deep','bottom')),atol=1.e-6)
            rows.append(record)
            for t in range(250 if case=='smooth' else 0,500,50):
                select = (d['burial']>=t)&(d['burial']<t+50)
                group,inv = np.unique(pair[select],axis=0,return_inverse=True)
                for label,km in zip(group,np.bincount(inv,total[select]),strict=True):
                    parts.append(dict(**key,age=t,donor=label[0],host=label[1],km=km))
            print(code,case,region,step,round(base,1),round(record['predicted'],1),maxerr,flush=True)
    if case=='smooth':
        for r in history:
            r['young50'] = ''
    for label,data in [('paths',rows),('groups',parts),('dated',history)]:
        save(OUT/case/(code+'-'+label+'.csv'),data)


if __name__=='__main__':
    label,case = sys.argv[1:]
    (OUT/case).mkdir(exist_ok=True)
    measure(label,case)
