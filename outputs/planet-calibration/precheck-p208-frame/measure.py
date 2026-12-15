"""Compare the same material footprints and map coordinates across the three histories."""
import csv
import json
import sys
import numpy as np
from planet_grid.fields import equirect_nodes
from planet_reviews.atlas_terrain import reduce_grid, readings
from scripts.earth_windows import OUT as WIN, ROOT, AGES
from scripts.earth_event_atlas import save
from scripts.earth_window_read import Regions
from scripts.earth_window_floor import local_metrics
from scripts.earth_drift import snapshot
from check import OUT, CubeSphere, sample, read_earth, reconstruction, matrix, pg, ATLAS

CASES = dict(original=WIN/'floor-control-250',africa=WIN/'frame208-africa',smooth=WIN/'frame208-smooth')
REGIONS = ('Australia','Amazon','Parana','Europe')
HIGH = tuple(k+'_higher' for k in REGIONS)
SOURCE = dict(zip(REGIONS,('usgs_au','sam_pts','sam_pts','grad_eu'),strict=True))


def native(name, age):
    base = ROOT/'forced' if name=='original' else CASES[name]
    with np.load(base/f'{age:03}.npz') as d:
        return d['elevation_m'].astype(float)


def early(g):
    reg=Regions(g)
    m,_=reconstruction()
    p=pg.RotationModel(str(ATLAS/'PALEOMAP_PlateModel.rot'))
    rows,local=[],[]
    c=np.isnan(np.load(ROOT/'initial.npz')['ages'])
    a=g.area/g.area.sum()
    for age in (250,240,210):
        dem=read_earth(age)
        r=matrix(p,701,age)@matrix(m,701,age).T
        for case,folder in CASES.items():
            z=native(case,age)
            w=reg.paths['world'][age]
            for name,mask,row in local_metrics(reg,age,z[w]):
                if name not in REGIONS+HIGH:
                    continue
                if age==250:
                    with np.load((ROOT if case=='original' else folder)/'relief.npz') as d:
                        row['crust_km']=np.average(d['thick'][w[mask]],weights=reg.a[mask])/1000
                else:
                    row['crust_km']=np.nan
                local.append(dict(case=case,age=age,region=name,**row))
            for frame,xyz in [('original',g.xyz),('africa',g.xyz@r.T)]:
                ref=sample(dem,xyz)
                err=abs(z-ref)
                rows.append(dict(age=age,case=case,reference=frame,
                                 disagreement=100*a[(z>0)!=(ref>0)].sum(),mae=a@err,
                                 initial_cont_mae=np.average(err[c],weights=a[c]) if age==250 else np.nan))
    save(OUT/'location.csv',rows)
    save(OUT/'early.csv',local)
    for row in rows:
        print(row['age'],row['case'],row['reference'],round(row['disagreement'],2),round(row['mae']))
    for name in REGIONS:
        print(name,[(r['age'],r['case'],round(r['z']),round(r['crust_km'],2)) for r in local if r['region']==name])


def table(path):
    with path.open() as f:
        return list(csv.DictReader(f))


def late():
    results=[]
    for case,folder in CASES.items():
        depth=[r for r in table(folder/'depth.csv') if int(r['age'])<=30 and int(r.get('fixed',0))==0]
        tag='control' if case=='original' else folder.name
        moho=table(WIN/f'crust-{tag}.csv')
        regions=table(folder/'regions.csv')
        for key in REGIONS:
            sample=[r for r in depth if r['region']==key]
            higher=[r for r in depth if r['region']==key+'_higher']
            assert len(sample)==len(higher)==31
            end,=[r for r in regions if r['region']==key and int(r['age'])==0]
            h,=[r for r in moho if r['region']==key and r['field']==SOURCE[key]]
            row=dict(case=case,region=key,**{k:np.mean([float(r[k]) for r in sample])
                                          for k in ['deficit','low','mae','wet','z']},
                     higher=np.mean([float(r['mae']) for r in higher]),moho=float(h['mae']),
                     **{'end_'+k:float(end[k]) for k in ('z','raw_wet','marine_wet','raw_low','marine_low')})
            print(case,key,*[round(x,3) for x in list(row.values())[2:]])
            results.append(row)
    save(OUT/'late.csv',results)


def events():
    # Calendar windows selected in pass 207, before the registration branches.
    windows={'Australia':[(200,199),(115,90),(30,0)],'Amazon':[(165,130),(103,102)],
             'Parana':[(30,0)],'Europe':[(240,210),(40,0)]}
    rows=[]
    for case,folder in CASES.items():
        depth={(r['region'],int(r['age'])):r for r in table(folder/'depth.csv') if int(r.get('fixed',0))==0}
        for region,intervals in windows.items():
            for start,end in intervals:
                before,after=depth[region,start],depth[region,end]
                dz=float(after['z'])-float(before['z'])
                sea=float(after['sea'])-float(before['sea'])
                rows.append(dict(case=case,region=region,start=start,end=end,relative=dz,bed=dz+sea,sea=sea,
                                 wet_change=float(after['wet'])-float(before['wet'])))
    save(OUT/'events.csv',rows)


def maps(g,forced):
    idx=equirect_nodes(g,720)
    def load(t):
        with np.load(ROOT/'forced'/f'{t:03}.npz' if forced else snapshot(ROOT/'historical',0,t)) as d:
            return reduce_grid(d['elevation_m'][idx],4).astype('f4')
    result={'earth': np.stack([read_earth(age) for age in AGES]), 'original':np.stack([load(t) for t in AGES])}
    for case in ('africa','smooth'):
        root=CASES[case] if forced else OUT/f'free-{case}'
        with np.load(root/'atlas.npz') as d:
            np.testing.assert_array_equal(d['age'],AGES)
            result[case]=d['z']
    return result


def global_scores(g):
    rows=[]
    for forced in (True,False):
        kind='prescribed' if forced else 'free'
        fields=maps(g,forced)
        for case,series in fields.items():
            for age,z in zip(AGES,series,strict=True):
                for mode,stats in readings(z).items():
                    rows.append(dict(kind=kind,case=case,age=age,mode=mode,land=stats['land_pct'],
                                     low=stats['bands_pct_land'][0],high=stats['above_1km_pct_land'],
                                     median=stats['median_m'],roughness=stats['dry_step_m']))
            if case in ('africa','smooth'):
                root=CASES[case] if forced else OUT/f'free-{case}'
                history=[json.loads(line) for line in (root/'log.jsonl').read_text().splitlines()]
                assert [r['t'] for r in history]==list(range(-250,1))
                peak=max(history,key=lambda r:r['peak'])
                print(kind,case,peak['t'],peak['peak'],min(r['minimum'] for r in history),
                      max(abs(r['water']-1.335e9) for r in history))
    save(OUT/'global.csv',rows)


if __name__=='__main__':
    g=CubeSphere(217)
    early(g)
    if 'end' in sys.argv:
        late()
        events()
        global_scores(g)
