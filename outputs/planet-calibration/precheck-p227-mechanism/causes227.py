"""Surface budgets and paired controls in metres, on the pass 226 site support."""
import numpy as np
from replay227 import OUT, ORIGINAL
from scripts.earth_event_atlas import save, coords
from planet_reviews.geography import wmedian


def regions(a):
    lat = 89.5 - a['cells']//360
    au = a['region']==0
    return {'Amazon':a['region']==1, 'Parana':a['region']==2, 'Australia':au,
            'North':au & (lat > -25), 'South':au & (lat < -25)}


def windows(name):
    if name in ('Amazon','Parana'):
        return [(40,25),(40,10),(40,35),(35,30),(30,25),(25,20),(20,15),(15,10)]
    return [(30,15),(30,0),(30,25),(25,20),(20,15),(15,10),(10,0)]


def wet_split(a,b,wa,wb,factor=3300/2270):
    """Symmetric two-factor split of the additional water term."""
    return ((b-a)*(wa+wb)*(factor-1)/2, (b+a)*(wb-wa)*(factor-1)/2)


def samples(path, start=0, end=42):
    rows = []
    for t in range(start,end+1):
        with np.load(path/f'{t:03}.npz') as f:
            rows.append(dict(f))
    return {k:np.stack([r[k] for r in rows]) for k in rows[0]}


def load():
    a = dict(np.load(ORIGINAL/'points.npz'))
    x = samples(ORIGINAL/'sample')
    with np.load(ORIGINAL/'response.npz') as d:
        x.update({k:d[k][:43] for k in d})
    x['thermal_extra'] = x['thermal']-x['dry_thermal']
    x['sed_support'] = x['base']-x['bare']
    np.testing.assert_allclose(x['ground'],sum(x[k] for k in
        ('base','air','wet_extra','swell','dry_thermal','thermal_extra')),atol=1.e-7)
    assert (a['key'][:43]>=0).all()
    return a,x


def main(evolved):
    OUT.mkdir(parents=True, exist_ok=True)
    a,x = load()
    if evolved:
        c = samples(OUT/'continuous',end=41)
        audit = []
        for t in range(41,-1,-1):
            audit.append(dict(age=t,global_missing=c['missing'][t],global_added=c['added'][t],
                              tracked_missing=np.count_nonzero(~c['alive'][t]),
                              reader_mismatch=np.count_nonzero(c['reader'][t]!=x['reader'][t]),
                              max_air_difference_m=np.max(np.abs(c['air'][t]-x['air'][t]))))
        save(OUT/'pairing.csv',audit)
        assert c['alive'].all()
        np.testing.assert_array_equal(c['reader'], x['reader'][:42])
        for k in ['ground','air','sed','thick']:
            x['run_'+k] = c[k]
        x['run_sea'] = np.broadcast_to(c['sea'][:,None], c['ground'].shape)
        jumps = []
        for name,site,t in [('Australia',15144,6),('Amazon',12703,22),('Parana',15369,22)]:
            m = regions(a)[name]
            j = np.flatnonzero(a['site']==site).item()
            old, new = [-np.diff(h[:42],axis=0) for h in (x['ground'],c['ground'])]
            exact = x['exact'][1:42] & x['exact'][:41]
            for subset,ok in [('all',np.broadcast_to(m,old.shape)),('exact',exact&m)]:
                u,v = old[ok],new[ok]
                jumps.append(dict(region=name,subset=subset,site=site,older=t,younger=t-1,
                                  original_m=old[t-1,j],continuous_m=new[t-1,j],
                                  pairs=len(u),old_large=np.count_nonzero(abs(u)>=100),
                                  new_large=np.count_nonzero(abs(v)>=100),
                                  resolved=np.count_nonzero((abs(u)>=100)&(abs(v)<100)),
                                  introduced=np.count_nonzero((abs(u)<100)&(abs(v)>=100))))
        save(OUT/'jumps.csv',jumps)
    keys = ['ground','sea','base','bare','sed_support','air','wet_extra','swell','thermal',
            'dry_thermal','thermal_extra','no_extra','no_slab','no_sed','smooth','flat',
            'continuous','slab_only','thick','sed']+[s for s in x if s.startswith('run_')]
    rows, detail = [], []
    for name, mask in regions(a).items():
        weights = a['area'][mask]
        def avg(q):
            return np.average(q[mask],weights=weights)
        for old,young in windows(name):
            row = dict(region=name,older=old,younger=young)
            row.update({k:avg(x[k][young]-x[k][old]) for k in keys})
            wa,wb = (x['wet'][t].astype(float) for t in (old,young))
            deep,flag = wet_split(x['air'][old],x['air'][young],wa,wb)
            np.testing.assert_allclose(deep+flag,x['wet_extra'][young]-x['wet_extra'][old],atol=1e-7)
            row.update(wet_field=avg(deep),wet_switch=avg(flag))
            exact = mask & x['exact'][old] & x['exact'][young] & x['cont'][old] & x['cont'][young]
            row['paired_sites'] = exact.sum()
            for k in ['ground','continuous']+(['run_ground'] if evolved else []):
                change = x[k][young]-x[k][old]
                row[k+'_median'] = wmedian(change[mask],weights)
                row[k+'_same_reader'] = np.average(change[exact], weights=a['area'][exact])
                row[k+'_start'] = avg(x[k][old])
                row[k+'_end'] = avg(x[k][young])
            # Identify where the discrepancy between the two rules arises.
            for label,t in [('start',old),('end',young)]:
                lon,lat = coords(a['pos'][t])
                row['lon_'+label] = avg(lon)
                row['lat_'+label] = avg(lat)
                lag = x['wet'][t].astype(bool)
                dry = (x['base'][t]+x['swell'][t]>x['loading'][t])
                gap = x['ground'][t]-x['slab_only'][t]
                row['over_'+label] = avg(gap*lag*dry)
                row['other_'+label] = avg(gap*(~lag | ~dry))
            rows.append(row)
        for old in range(41,0,-1):
            row = dict(region=name,older=old,younger=old-1)
            row.update({k:avg(x[k][old-1]-x[k][old]) for k in keys})
            detail.append(row)
    for table in (rows,detail):
        for r in [q for q in table if q['region']=='North']:
            s = next(q for q in table if q['region']=='South' and
                     (q['older'],q['younger'])==(r['older'],r['younger']))
            diff = {k:v-s[k] for k,v in r.items() if k not in
                    ('region','older','younger','paired_sites') and not k.endswith('_median')}
            table.append(dict(region='North minus South',older=r['older'],younger=r['younger'],**diff))
    save(OUT/'contributions.csv',rows)
    save(OUT/'steps.csv',detail)


if __name__=='__main__':
    import sys
    main('--frozen' not in sys.argv)
