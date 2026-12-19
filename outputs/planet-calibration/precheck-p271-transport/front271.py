"""Compare removal IDs with the actual chosen front and independent Müller samples."""
from base271 import OUT,np,save
from earth244 import PATHS,records
from coverage269 import nearest,offset,nearest_nodes,CubeSphere,ROOT,trench_geometry
from base269 import inputs


def paid(log,start=225,end=205):
    batches = []
    for t in range(start,end-1,-1):
        with np.load(OUT/'fronts'/f'loss-{t:03}.npz') as f:
            d = {k:f[k] for k in ('front_time','front_down','front_over','pos','entry','down','over',
                                  'area','mass','speed','direction','source','site')}
        d['age'] = -d['entry'].astype(int)
        d['obs'] = -d['front_time'].astype(int)
        d['confirmed'] = np.full(len(d['age']),t)
        for k,when in [('down','confirmed'),('over','confirmed'),('front_down','obs'),('front_over','obs')]:
            d[k] = np.array([log[a]['ids'].get(str(i),-1) for a,i in zip(d[when],d[k])])
        batches.append(d)
    return {k:np.concatenate([x[k] for x in batches]) for k in batches[0]}


def main():
    control = inputs('local')
    log = records(PATHS['local'],[250])
    d = paid(log)
    e = trench_geometry()
    rows,summary = [],[]
    grid = CubeSphere(217)
    for t in (220,210):
        use = np.flatnonzero((d['age']==t)&(d['down']==505)&(d['over']==301))
        old = (control['burial']==t)&(control['donor']==505)&(control['host']==301)
        for k in ('pos','area','mass','direction','speed'):
            np.testing.assert_array_equal(d[k][use],control[k][old])
        assert min(d['front_down'][use].min(),d['front_over'][use].min())>=0
        for clock in ('age','obs'):
            j = np.empty(len(use),int)
            dist = np.empty(len(use))
            motion = np.empty(len(use),int)
            for a in np.unique(d[clock][use]):
                sel = d[clock][use]==a
                ref = np.flatnonzero(e['burial']==a)
                hit,dist[sel] = nearest(d['pos'][use[sel]],e,ref)
                j[sel] = hit
                with np.load(ROOT/f'stages/{a:03}.npz') as f:
                    points = offset(e['pos'][hit],e['direction'][hit],1.)
                    motion[sel] = f['owner'][nearest_nodes(grid,points)]
            src,host = d['front_down'][use],d['front_over'][use]
            same = (src==e['donor'][j])&(host==e['host'][j])
            group = np.column_stack([src,host,e['donor'][j],e['host'][j],np.isfinite(e['age'][j])])
            for pair in np.unique(group,axis=0):
                i = (group==pair).all(1)
                where = use[i]
                a,b,c,h,known = pair
                rows.append(dict(ma=t,clock=clock,down=a,host=b,refDown=c,refHost=h,known=known,
                    n=i.sum(),km2=d['area'][where].sum()/1.e6,kg=d['mass'][where].sum(),
                    motionHost=(motion[i]==b).sum(),motionRef=(motion[i]==h).sum(),
                    km=np.median(dist[i]),maxKm=np.max(dist[i])))
            summary.append(dict(ma=t,clock=clock,n=len(use),same=same.sum(),changed=((src!=505)|(host!=301)).sum(),
                   earlier=(d['obs'][use]>t).sum(),later=(d['obs'][use]<t).sum(),
                   area=d['area'][use].sum()/1.e6,kg=d['mass'][use].sum(),
                   opposed=((d['direction'][use]*e['direction'][j]).sum(1)<0).sum()))
    save(OUT/'fronts.csv',rows)
    save(OUT/'summary.csv',summary)


if __name__=='__main__':
    main()
