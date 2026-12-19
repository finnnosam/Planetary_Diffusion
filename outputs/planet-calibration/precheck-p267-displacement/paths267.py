"""Source of the rise of surviving old markers, with independent path measurements."""
from score267 import OUT,CODES,np,save,inside,name,supply,projector,sys
from area267 import R,LIMIT,CUT,mf
from stream267 import volume,Stream

REGIONS = ['pacific','africa']


def radial(g,x,p,z):
    if isinstance(g,Stream):
        u,_ = g.velocity(g.coefficients(x),p,volume(R-z))
        return u/(R-z)**2
    c = g.op.coefficients(x)
    u,_ = g.op.velocity(c,p,CUT+(g.index(z)+.5)*mf.LAYER_M,CUT)
    return u*np.minimum(1.,(LIMIT-z)/(.5*g.width))


def returning(code,d,case):
    folder = OUT/case
    tr = np.load(folder/(code+'-traces.npy'),mmap_mode='r')
    heat = np.load(folder/(code+'-heat.npy'),mmap_mode='r')
    old = d['burial']>=250
    index = np.cumsum(old)-1
    with np.load(name(code,case)) as f:
        ids,p,z,live,peak = [f[k] for k in ('ids','pos','z','live','maximum')]
        series = f['x'][::2]
    sel = old[ids]&(z>=1700.e3)&(z<2500.e3)&(peak>=2500.e3)&(live>0)
    sel &= inside('pacific',p)|inside('africa',p)
    ids,p,z,live,peak = [v[sel] for v in (ids,p,z,live,peak)]
    m = live*d['mass'][ids]
    points = tr[:,index[ids]].astype(float)
    np.testing.assert_allclose(points[0,:,:3],p,atol=1.e-7)
    np.testing.assert_allclose(points[0,:,3],z,atol=.2)
    np.testing.assert_allclose(points[0,:,4],live,atol=1.e-7)
    positions = points[:,:,:3]
    positions /= np.linalg.norm(positions,axis=2)[:,:,None]
    depth = points[:,:,3]
    rec = mf.SlabRecord()
    t = 660.e3*rec.cd/(R*rec.sd)
    entry = d['pos'][ids]*np.cos(t)+d['direction'][ids]*np.sin(t)
    chord = p-entry
    length = np.linalg.norm(chord,axis=1)
    target = length*(R-z)*.001
    axis = chord*((R-z)*.001/length)[:,None]
    return ids,p,z,m,peak,entry,target,axis,positions,depth,heat,series


def measure(code,d,case,rows):
    g = projector(case)
    ids,p,z,m,peak,entry,target,axis,positions,depth,heat,series = returning(code,d,case)
    k = np.arange(len(ids))
    velocity = np.zeros((2,len(series),len(k)))
    for i,x in enumerate(series):
        use = np.isfinite(depth[i])
        if not use.any():
            continue
        for b,y in enumerate((heat[i],x-heat[i])):
            velocity[b,i,use] = radial(g,y,positions[i,use],depth[i,use])
    for step in (1,2):
        h = depth[::step]
        age = np.nanargmax(h,axis=0)
        top = h[age,k]
        pos = positions[::step]
        where = pos[age,k]
        valid = np.isfinite(h)
        assert not ((~valid[:-1])&valid[1:]).any()
        # Append the exact 660 km entry to each sampled path.
        route = np.where(valid[:,:,None],pos,entry[None])
        route = np.concatenate([route,entry[None]])
        depths = np.vstack([np.where(valid,h,660.e3),np.full(len(k),660.e3)])
        advance = np.einsum('ijk,jk->ij',-np.diff(route,axis=0),axis)
        np.testing.assert_allclose(advance.sum(0),target,atol=1.e-5)
        basal = .5*(depths[1:]+depths[:-1])>=2500.e3
        before = ((where-entry)*axis).sum(1)
        # Integrate from the deepest sample forward, using outward-positive m/yr.
        v = velocity[:,::step]
        up = ((v[:,1:]+v[:,:-1])*.5*(np.arange(len(pos)-1)[:,None]<age)).sum(1)*step*1.e4
        for key in REGIONS:
            use = inside(key,p)
            def avg(y):
                return np.average(y[use],weights=m[use])
            rise = avg((top-z)*.001)
            hot,cold = map(avg,up)
            rows.append(dict(code=code,case=case,region=key,step=step*10,kg=m[use].sum(),
                burial=avg(d['burial'][ids]),age=avg(age)*step*10,peak=avg(top)*.001,
                gap=avg(LIMIT-peak)*.001,already=avg(inside(key,where)),everBase=avg(top>=2500.e3),
                reach=avg(target),before=avg(before),basal=avg((advance*basal).sum(0)),
                rise=rise,hot=hot,cold=cold,residual=rise-hot-cold))
    print(code,case,len(ids),flush=True)


if __name__=='__main__':
    rows = []
    for code in CODES:
        d = supply(code,500)
        for case in sys.argv[1:] or ['control','midpoint','both','smooth','exchange']:
            measure(code,d,case,rows)
    save(OUT/'paths.csv',rows)
