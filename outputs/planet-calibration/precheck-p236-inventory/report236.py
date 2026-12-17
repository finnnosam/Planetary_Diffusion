"""Compare recorded deposits with fixed-geometry diagnostic allocations."""
import csv
import json
import numpy as np
from inventory236 import (OUT,OLD,BASE,CELL,ROOT,SOURCE,thermal,CubeSphere,save,sources,
                          Q,SET,INIT,DATE,PRIOR,COPY,HOLE,RESET,VACANT,REST,A,B,C,T)
from compare234 import ledger, trench


def controls():
    g = CubeSphere(217)
    rows = []
    for run in ('prescribed','earth','1001'):
        folder = OUT if run=='prescribed' else OUT/run
        a = np.zeros(5)
        for t in range(249,224,-1):
            with np.load(folder/f'edge-{t:03}.npz') as f:
                w = g.area[f['dst']%g.size]*1e-6
                kind = f['kind']
                a[:3] += np.bincount(kind,w,minlength=3)
                c = kind==0
                a[3] += w[c]@np.isin(f['edge'][c],f['ocean'].cumsum()).mean(1)
                a[4] += w[c]@(f['birth'][c]-t)
        rows.append(dict(run=run,overlap=a[0],gap=a[1],hole=a[2],surviving_share=a[3]/a[0],
                         overlap_myr=a[4]/a[0]))
        print(rows[-1])
    save(OUT/'controls.csv',rows)


def report():
    d = ledger()
    e = trench()
    m = np.load(OUT/'mass.npy')
    g = CubeSphere(217)
    np.testing.assert_array_equal(m[:,0],d['confirmation'])
    np.testing.assert_array_equal(m[:,1],d['down']*g.size+d['site'])
    np.testing.assert_array_equal(m[:,2],d['burial'])
    np.testing.assert_array_equal(m[:,3],d['mass'])
    x = m[:,4:]
    np.testing.assert_allclose(x[:,DATE],-d['born'],atol=.001,rtol=0)
    tag = x[:,Q]>0
    w = d['area']/1.e6
    v = d['mass']
    warm = np.load(ROOT/'initial.npz')['ages'][CELL]
    a0 = g.area[CELL]/1.e6
    def kg(delta):
        return thermal(np.maximum(0.,d['age']-delta))*d['area']
    def reset(k):
        return kg(np.maximum(0.,x[:,DATE]-x[:,k]))
    shots = {'recorded':v,'zero_start_cell':kg(warm*x[:,Q]),'zero_start_cohort':kg(x[:,PRIOR]),
             'young_overlap':reset(COPY),'young_hole':reset(HOLE),'young_both':reset(RESET),
             'young_vacated':reset(VACANT),'young_rest':reset(REST),
             'young_poststart_only':np.where(x[:,INIT]==0,reset(COPY),v),
             'allocated':v*x[:,T]/w}
    groups = lambda r: dict(middle=r['mid'],pulse=r['pulse'],
                            global_window=(r['burial']>=76)&(r['burial']<=84),
                            east_window=(r['burial']>=76)&(r['burial']<=84)&r['in_box'])
    rows = []
    for region,take in groups(d).items():
        for name,mass in shots.items():
            area = x[:,T] if name=='allocated' else w
            rows.append(dict(region=region,trial=name,km2=area[take].sum(),kg=mass[take].sum(),
                             kg_m2=mass[take].sum()/area[take].sum()/1e6))
        j = groups(e)[region]
        rows.append(dict(region=region,trial='E3',km2=e['area'][j].sum()/1.e6,kg=e['mass'][j].sum(),
                         kg_m2=e['mass'][j].sum()/e['area'][j].sum()))
    save(OUT/'sensitivity.csv',rows)
    good = np.abs(np.load(SOURCE/'audit.npz')['error'])<.001
    verified = np.zeros(len(m),bool)
    np.testing.assert_array_equal(sources()['mass'],v[d['mid']])
    verified[d['mid']] = good
    rows = []
    for region,take in dict(full=np.ones(len(m),bool),verified=verified,**groups(d)).items():
        for col,qty,name in [(Q,A,'95275'),(SET,B,'196'),(INIT,C,'initial')]:
            use = take&(x[:,col]>0)
            rows.append(dict(region=region,tag=name,entries=use.sum(),weighted_km2=w[use]@x[use,col],
                             finite_km2=x[use,qty].sum(),assigned_kg=v[use]@x[use,col],
                             finite_frozen_kg=(thermal(warm)*x[use,qty].sum()*1.e6 if col==Q else None),
                             finite_cooled_kg=(thermal(250+warm-d['burial'][use])@x[use,qty]*1.e6 if col==Q else None)))
    save(OUT/'tags.csv',rows)
    stats = list(csv.DictReader(open(OUT/'inventory.csv')))
    def values(key):
        return np.array([float(r[key]) for r in stats])
    np.testing.assert_allclose(a0,values('finite')[-1]+values('other').sum()+values('debited').sum())
    np.testing.assert_allclose(values('deposited').sum(),x[:,A].sum())
    print('tag area, thermal kg',a0,a0*1.e6*thermal(warm))
    for k in ('matched','lost','copies','holes','debited','deposited','other','vacated','reactivated','reused'):
        print(k,values(k).sum())
    for k in ('label','live','read_area','max_error'):
        i = values(k).argmax()
        print(k,values(k)[i],stats[i]['age'])
    print('first and last',m[tag][[0,-1],:4])
    print('last',stats[-1])
    saves = [dict(age=t,count=int(j.sum()),entry_kg=v[j].sum(),weighted_km2=w[j]@x[j,Q],
                  allocated_km2=x[j,A].sum(),sensitivity_kg=(v[j]-shots['zero_start_cell'][j]).sum())
             for t in range(249,24,-1) if (j:=tag&(m[:,0]==t)).any()]
    save(OUT/'entries.csv',saves)
    print('water',max(abs(json.loads(s)['water']-1335e6) for f in
                      [*OUT.glob('control-*.jsonl'),*OUT.glob('*/history.jsonl')] for s in f.read_text().splitlines()))


if __name__=='__main__':
    controls()
    report()
