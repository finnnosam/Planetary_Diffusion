"""Locate changes on fixed reference area and report their height budgets."""
import csv
from pathlib import Path
import numpy as np
from scripts.earth_event_atlas import save
from scripts.earth_windows import OUT

FIELDS = ['area','z','bed','sea','crust','solid','base','load','bulk','bend','ocean','thermal','dynamic',
          'random','swell','placed','wet_gain','marine_wet','raw_wet','main','marine_low','marine_patch',
          'raw_high','plate_thick','plate_sed','missing','same','hidden','sill']


def data(path=OUT/'control/regions.csv'):
    with path.open() as f:
        rows = list(csv.DictReader(f))
    for name in dict.fromkeys(r['region'] for r in rows):
        cells = [r for r in rows if r['region']==name]
        yield name,{key:np.array([float(r[key]) for r in cells]) for key in rows[0] if key!='region'}


def intervals(ok):
    starts, ends = np.where(np.diff(np.r_[0,ok,0]))[0].reshape(-1,2).T
    return list(zip(starts,ends-1))


def report():
    dates = []
    components = []
    for name,r in data():
        t = r['age'].astype(int)
        assert np.array_equal(t,np.arange(250,-1,-1))
        wet = r['marine_wet']/r['area']
        main = r['main']/r['area']
        high = r['raw_high']/r['area']
        target = high if name.startswith('Europe') else wet
        recent = t<=51
        def biggest(v,k,sel):
            i = np.argmax(np.where(sel[:-k],np.diff(v) if k==1 else v[k:]-v[:-k],-np.inf))
            return i,i+k
        def record(label,i,j):
            row = dict(region=name,episode=label,start=t[i],end=t[j],initial=target[i],final=target[j])
            row.update({k:r[k][j]-r[k][i] for k in FIELDS})
            row.update({k+'_sum':r[k][i+1:j+1].sum() for k in
                        ('rift','flow','stack','cut','deposit','moved','hidden')})
            np.testing.assert_allclose(row['bed'],sum(row[k] for k in
                ('base','load','bulk','bend','ocean','thermal','dynamic')),atol=1e-5)
            np.testing.assert_allclose(row['z'],row['bed']-row['sea'],atol=1e-5)
            dates.append(row)
            return f'{t[i]}-{t[j]} {100*(target[j]-target[i]):.1f}'
        sustained = [(i,j) for i,j in intervals(target>=.5) if j-i>=4]
        for i,j in sustained:
            components.append(dict(region=name,start=t[i],end=t[j],duration=j-i+1))
        s = []
        for period,sel in [('full',t>0),('late',recent)]:
            for k in (1,10):
                s.append(record(f'{period}_{k}',*biggest(target,k,sel)))
            if period=='full':
                record('rise_10',*biggest(r['z'],10,sel))
                record('fall_10',*biggest(-r['z'],10,sel))
        for i,j in sustained:
            record('onset',max(i-1,0),i)
        if 'sill' in r and np.isfinite(r['sill']).any():
            gates = intervals(r['sill']<=0)
            if gates:
                record('last_gate',max(gates[-1][0]-1,0),gates[-1][0])
        for a,b in [(250,210),(240,210),(200,199),(130,90),(51,0),(40,0),(30,20),(20,0),(250,0)]:
            record('fixed',250-a,250-b)
        if '_higher' not in name:
            print(name,', '.join(s),'sustained',','.join(f'{t[i]}-{t[j]}' for i,j in sustained),
                  'z0',round(r['z'][-1]),'wet0',round(r['marine_wet'][-1],3))
    save(OUT/'events.csv',dates)
    save(OUT/'intervals.csv',components)


if __name__=='__main__':
    report()
