"""Validate the two cohorts, remapped material, positive deposits and total supply."""
from collections import Counter
import csv

import numpy as np
from run240 import OUT, PREVIOUS, OUTPUTS
from compare237 import CONTACT, read, save
from compare235 import regions, CubeSphere

CASES = OUTPUTS/'earth-andes-239'


def table(folder,file):
    with (folder/f'{file}.csv').open() as f:
        return list(csv.DictReader(f))


def positive(f):
    a = list(zip(f['down'],f['site'],f['born']))
    assert len(set(a))==len(a)
    assert np.all(f['area']>0) and np.all(f['mass']>0)
    assert np.all(f['speed']>0) and np.all(f['down']!=f['over'])
    return {k:j for j,k in enumerate(a)}


def removed(f):
    a = list(zip(f['removed_down'],f['removed_site'],f['removed_born']))
    assert len(set(a))==len(a)
    return {k:j for j,k in enumerate(a)}


def regional_counts(g):
    """Separate confirmation counts from area and entry dates at the trench."""
    rows = []
    for name,path in [('control',CONTACT/'baseline'),('footprint',PREVIOUS/'footprint-42'),
                      ('incoming',OUT/'incoming-42'),('full',OUT/'incoming-250')]:
        for age in range(32,7,-1):
            with np.load(path/f'loss-{age:03}.npz') as f:
                lost = regions(g.xyz[f['removed_node']])['Andes']
                accepted = regions(f['pos'])['Andes']
                rows.append(dict(run=name,confirmation=age,lost=lost.sum(),
                                 matched=f['removed_match'][lost].sum(),
                                 deposits=accepted.sum(),covered=(accepted&(f['source']>=5)).sum(),
                                 km2=f['area'][accepted].sum()/1e6))
    save(OUT/'counts.csv',rows)
    for key in ('control','footprint','incoming','full'):
        print(key,{k:sum(r[k] for r in rows if r['run']==key)
                   for k in ('lost','matched','deposits','covered','km2')})


def branch(g,name,start):
    path = OUT/f'{name}-{start}'
    control = PREVIOUS/f'{name.replace("incoming","footprint")}-{start}'
    totals,details = [],[]
    cohort = [r for r in table(CASES,'lineage') if r['grid']=='5' or r['origin']=='restart']
    absent = {(59,int(r['site']),float(r['born'])) for r in table(CASES,'lineage')
              if r['grid']=='59' and r['origin']!='restart'}
    for row in read(path/f'replay-{start}.jsonl'):
        age = row['age']
        with np.load(path/f'loss-{age:03}.npz') as f, np.load(control/f'loss-{age:03}.npz') as b:
            x,y = positive(b),positive(f)
            old,new = removed(b),removed(f)
            np.testing.assert_allclose(f['mass'].sum(),row['supply']['supplied_kg'],rtol=1.e-12)
            assert all(f['removed_match'][new[a]] for a in y)
            shared = sorted(x.keys()&y.keys())
            i,j = [np.array([d[k] for k in shared],int) for d in (x,y)]
            keep = sorted(old.keys()&new.keys())
            r,s = [np.array([d[k] for k in keep],int) for d in (old,new)]
            same = (b['removed_over'][r]==f['removed_over'][s])&(b['removed_node'][r]==f['removed_node'][s])
            totals.append(dict(run=path.name,age=age,before=len(old),after=len(new),
                               same_removal=int(same.sum()),positive_before=len(x),positive_after=len(y),
                               lost=len(x)-len(shared),added=len(y)-len(shared),
                               changed_date=int((b['entry'][i]!=f['entry'][j]).sum()),
                               changed_cell=int((b['cell'][i]!=f['cell'][j]).sum()),
                               changed_area=int((abs(b['area'][i]-f['area'][j])>1.e-4).sum()),
                               covered=int((f['source']>=5).sum()),intermediate=int((f['source']==7).sum())))
            if start!=42 or name!='incoming-unique':
                continue
            if 8<=age<=32:
                lost_copy = absent&new.keys()
                # An address used earlier against another host is not the original Andes record.
                totals[-1]['old_copies'] = sum(f['removed_over'][new[k]]==42 and
                                               regions(g.xyz[[f['removed_node'][new[k]]]])['Andes'][0]
                                               for k in lost_copy)
            else:
                totals[-1]['old_copies'] = 0
            for a in cohort:
                grid5 = a['grid']=='5'
                if age!=int(a['u'] if grid5 else a['age']):
                    continue
                k = (5,int(a['site']),float(a['born'])) if grid5 else (
                    int(a['end_grid']),int(a['end_site']),float(a['born']))
                h = y.get(k)
                ident = k in old and k in new and all(b[n][old[k]]==f[n][new[k]]
                                                       for n in ('removed_node','removed_over'))
                origin = 'common' if a['same']=='True' else 'different' if grid5 else 'transfer'
                details.append(dict(group=origin,original_site=a['site'],grid=k[0],site=k[1],t=age,
                                    identical_loss=int(ident),before=int(k in x),after=int(h is not None),
                                    source=int(f['source'][h]) if h is not None else 0,
                                    entry=-f['entry'][h] if h is not None else '',
                                    km2=f['area'][h]/1e6 if h is not None else 0))
    return totals,details


if __name__=='__main__':
    g = CubeSphere(217)
    rows = []
    for start in (42,100):
        for name in ('incoming-unique','incoming'):
            path = OUT/f'{name}-{start}'
            if not (path/f'replay-{start}.jsonl').exists():
                continue
            data,details = branch(g,name,start)
            rows.extend({'old_copies':'',**r} for r in data)
            print(path.name,len(data),{k:sum(r[k] for r in data) for k in data[0] if k not in ('run','age')})
            if details:
                which = {r['site']:float(r['represented']) for r in table(CASES,'results')
                         if r['same']=='1' and float(r['represented'])>0}
                for r in details:
                    if r['group']=='common' and r['original_site'] not in which:
                        r['group'] = 'co-moving'
                if len(data)==42:
                    assert len(details)==664 and all(r['identical_loss'] for r in details)
                    assert not any(r['old_copies'] for r in data)
                    common = [r for r in details if r['group']=='common']
                    assert len(common)==478 and all(r['after'] and not r['before'] for r in common)
                    np.testing.assert_allclose([r['km2'] for r in common],[which[r['original_site']] for r in common])
                    for r in details:
                        if r['group']=='transfer':
                            with np.load(CASES/'footprint'/f"{r['t']}.npz") as f:
                                j = (f['site']==r['site']) & (f['down']==r['grid']) & f['gone']
                                np.testing.assert_allclose(f['area'][j].item()/1e6,r['km2'])
                        if r['group']=='co-moving':
                            assert not r['after']
                print(Counter((r['group'],r['before'],r['after']) for r in details))
                save(OUT/'cohorts.csv',details)
    save(OUT/'deposits.csv',rows)
    if (OUT/'incoming-250/loss-008.npz').exists():
        regional_counts(g)
