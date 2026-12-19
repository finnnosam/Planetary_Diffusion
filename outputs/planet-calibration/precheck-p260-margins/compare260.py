"""Gravity, depth and thickness controls on the transported profiles."""
from run260 import (prev,OUT,path,patch,audit259,original,cold_branch,R,mf,np)
from audit259 import thermal,base,L,LAST,evaluate,budget,save,score,DATA,CODES,sites
from sites259 import prior,tables,cap
from compare257 import columns


def cases(code):
    for key in ('full','dynamic'):
        yield 'continuation',('partial' if key=='full' else 'base'),prev.path(code,key+'-outer')
    for p in ('continuation','30','100'):
        for k in ('base','cold'):
            if (p,k)!=('continuation','base'):
                yield p,k,path(code,f'dynamic-{p}-{k}')


def data(g,f,k):
    temp = f['free']+f['upper']
    with patch.object(audit259,'shift',cold_branch if k=='cold' else original):
        z = np.stack([thermal(g,t) for t in temp])
    return temp,z,('P' if k=='partial' else 'T')


def main():
    g = base.Thermal(48,1,L)
    stage = np.load(LAST/'vel.npy')[np.maximum(1,np.arange(0,251,5))]
    xyz,depth = sites()
    wang = np.loadtxt(DATA/'Wang660/MTZ_TOPO.dat')
    np.testing.assert_allclose(wang[:,4],depth)
    h = wang[:,6]
    print('Wang',depth.std(),h.std(),flush=True)
    with np.load(DATA/'historical_geoid/geoid.npz') as ref:
        def amplitude(v):
            return mf.spectrum(v,31)[2]**.5
        assert np.array_equal(ref['age_ma'],np.arange(0,251,5))
        history = [amplitude(a) for a in ref['geoid']]
    ref = [r for r in tables() if r['kind']=='slab']
    a,b = np.radians([[r[k] for r in ref] for k in ('lon','lat')])
    loc = np.stack([np.cos(b)*np.cos(a),np.cos(b)*np.sin(a),np.sin(b)],axis=1)
    j = (loc@xyz.T).argmax(1)
    rows,dated,slabs,crossings = [],[],[],[]
    for code in CODES:
        with np.load(prior(code,48)/'source.npz') as src:
            groups = []
            for first,second,t in [(902,101,100),(926,301,75),(901,301,0)]:
                m = (src['donor']==first)&(src['host']==second)&(abs(src['enter']-t)<=2.5)
                if first==902:
                    m &= (src['burial']>=100)&(src['burial']<125)
                groups.append((first,t,src['cross'][m],src['mass'][m]))
        for p,k,file in cases(code):
            with np.load(file) as f:
                temp,z,law = data(g,f,k)
                x = f['x']
                free,_ = evaluate(g.r,x,z,law,None,p)
                np.testing.assert_allclose(free[:,2],f[law.lower()],rtol=.0001,atol=.01)
            meta = dict(code=code,profile=p,phase_law=k)
            y,w = evaluate(g.r,x,z,law,stage,p)
            # Hold the observed 410 fixed to isolate the 660 error in thickness.
            depth_model = cap(y[0,2],xyz)
            depth_model -= depth_model.mean()
            hm = depth_model-wang[:,2]
            hm -= hm.mean()
            error = np.std(depth_model-depth)
            site = temp[0][g.bin(loc)]
            rows.append(dict(**meta,**score(y[0]),**budget(w,0,1,24),
                             **columns((R-g.r[:-8])/1000,x[0,:-8]),peak=temp[0].max(),
                             all_peak=temp.max(),median=np.median(site),cold_sites=(site>550.).sum(),
                             thickness=hm.std(),thick_corr=np.corrcoef(hm,h)[0,1],rmse=error,
                             thick_rmse=np.std(hm-h)))
            for r,v,i in zip(ref,site,j):
                slabs.append(dict(**meta,**r,estimate=1950.-r['kelvin'],temp=v,
                                  observed=depth[i]-depth.mean(),model=depth_model[i]))
            for i,field in enumerate(y):
                dated.append(dict(**meta,age=i*5,MF0=history[i],degree2=amplitude(field[0]),
                                  **budget(w,i,1,24)))
            for first,t,pts,mass in groups:
                a = temp[t//5][g.bin(pts)]
                crossings.append(dict(**meta,donor=first,age=t,cold=np.average(a,weights=mass),
                                      fraction=np.average(a>550.,weights=mass),
                                      depth=np.average(cap(y[t//5,2],pts),weights=mass)))
            print(meta,rows[-1]['chambat_VR'],rows[-1]['cap_km'],flush=True)
    for name,log in dict(profiles=rows,dated=dated,slabs=slabs,crossings=crossings).items():
        save(OUT/(name+'.csv'),log)


if __name__=='__main__':
    main()
