"""Stokes attribution along unmodified pre-250 Ma paths in the two controls."""
from paths267 import REGIONS,projector,inside,returning,supply,np,R,CUT,LIMIT,mf,save,OUT,CODES
from audit266 import BANDS


def measure(code,rows):
    case = 'control'
    g = projector(case)
    d = supply(code,500)
    _,p,_,m,_,_,_,axis,positions,depth,heat,series = returning(code,d,case)
    labels = ['total']+[material+'_'+band for material in ('warm','cold') for band in BANDS]
    samples = np.zeros((len(labels),len(series),len(p),2))
    for i,x in enumerate(series):
        use = np.isfinite(depth[i])
        if not use.any():
            continue
        xyz,dep = positions[i,use],depth[i,use]
        centers = CUT+(g.index(dep)+.5)*mf.LAYER_M
        def project(y):
            u,v = g.op.velocity(g.op.coefficients(y),xyz,centers,CUT)
            along = (v*axis[use]).sum(1)/(R-dep)*1.e6
            up = u*np.minimum(1.,(LIMIT-dep)/(.5*g.width))*1.e3
            return np.column_stack([along,up])
        samples[0,i,use] = project(x)
        j = 1
        for load in (heat[i],x-heat[i]):
            for lo,hi in BANDS.values():
                band = (g.z>=lo*1000)&(g.z<hi*1000)
                samples[j,i,use] = project(band[:,None]*load)
                j += 1
        np.testing.assert_allclose(samples[0,i],samples[1:,i].sum(0),atol=1.e-6)
    for step in (1,2):
        h = depth[::step]
        valid = np.isfinite(h)
        k = np.arange(len(h)-1)[:,None]
        rising = k<np.nanargmax(h,axis=0)
        low = .5*(h[1:]+h[:-1])>=2500.e3
        v = samples[:,::step]
        motion = (v[:,1:]+v[:,:-1])*(step*5)
        for region in REGIONS:
            select = inside(region,p)
            def avg(x):
                return np.average(x[:,select],weights=m[select],axis=1)
            for j,key in enumerate(labels):
                shift = motion[j,:,:,0]*valid[1:]
                up = motion[j,:,:,1]*rising
                rows.append(dict(code=code,region=region,step=step*10,source=key,
                    travel=avg(shift).sum(),basal=avg(shift*low).sum(),rise=avg(up).sum()))


if __name__=='__main__':
    rows = []
    for code in CODES:
        measure(code,rows)
    save(OUT/'drivers.csv',rows)
