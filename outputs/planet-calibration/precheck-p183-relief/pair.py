"""Paired draws. Persisting footprints require the same destination cell across all draws."""
import json
import numpy as np
from planet_grid.sphere_graph import CubeSphere
from planet_reviews.geography import marine_surface
from scripts.earth_start import comparison
from scripts.earth_history import read_earth
from history import OUT, AGES, NAMES, controls, metrics, restored
from read import MODES
from prior import label, JOBS


def maps(folder,age):
    with np.load(folder/f'{age}.npz') as f:
        return {k:f[k] for k in ('current_z','matched','z','marine')}


def events(d,g,mode):
    z = d['current_z']
    start = d['z']
    if mode=='marine':
        z = marine_surface(z,g)[0]
        start = d['marine']
    m = d['matched']
    return dict(high=m&(start<=1000)&(z>1000), drowned=m&(start>0)&(start<=200)&(z<=0))


def paired(name,mean,draw):
    directory = OUT/label(name,mean,draw)
    rows = [json.loads(r) for r in (directory/'history.jsonl').read_text().splitlines()]
    assert [r['t'] for r in rows]==list(range(-250,-209))
    summary = dict(warnings=rows[0].get('warnings',[]),maximum=max(r['peak'] for r in rows),
                   minimum=min(r['minimum'] for r in rows),water=max(abs(r['water']-1.335e9) for r in rows))
    frames = {}
    for age in AGES:
        if (directory/f'{age}.json').exists():
            frame = json.loads((directory/f'{age}.json').read_text())['actual']['atlas']
        else:
            frame = rows[250-age]['atlas']
        if age==240 and not mean and draw==0:
            known = np.load(controls(name)[2])[10]
            assert frame==comparison(read_earth(age),known)['1']
        frames[age] = {mode:dict(error=metrics(frame,mode),model=frame['model'][mode])
                       for mode in MODES}
    summary['frames'] = frames
    return summary


def verify():
    s,_ = restored(controls('attached')[0],None,True)
    for draw in range(3):
        if draw:
            ordinary = OUT/label('attached',False,draw)
            np.testing.assert_array_equal(np.load(ordinary/'start.npy'),s.state()['elevation_m'])
            future = np.load(ordinary/'future.npy')
        else:
            future = s.mantle._knots_at(s.mantle.unplaced,-210)
        mean = OUT/label('attached',True,draw)
        np.testing.assert_array_equal(np.load(mean/'start.npy'),np.load(OUT/'attached-mean-0/start.npy'))
        np.testing.assert_allclose(np.load(mean/'future.npy'),future,atol=1.e-9,rtol=0)
    np.testing.assert_allclose(np.load(OUT/'original-mean-0/future.npy'),
                               np.load(OUT/'attached-mean-0/future.npy'),atol=1.e-9,rtol=0)


def persist(g,mean,age,mode):
    masks = [events(maps(OUT/label('attached',mean,i),age),g,mode) for i in range(3)]
    out = {}
    for field in ('high','drowned'):
        a = np.stack([m[field] for m in masks])
        count = a.sum(axis=0)
        out[field] = dict(draws=[g.area[m].sum()/1e12 for m in a],
                          all=g.area[count==3].sum()/1e12,any=g.area[count>0].sum()/1e12)
    return out


def main():
    verify()
    g = CubeSphere(217)
    runs = {}
    for name,mean,draw in [*( (n,False,0) for n in NAMES),*JOBS]:
        key = label(name,mean,draw)
        r = runs[key] = paired(name,mean,draw)
        print(key,round(r['maximum']),r['warnings'])
        for mode in MODES:
            errors = [r['frames'][t][mode]['error'] for t in AGES]
            r[mode] = np.mean(errors[1:],axis=0)
            print(mode,'240',np.round(errors[0],2),'210',np.round(errors[-1],2),'later',np.round(r[mode],2))
    coverage = {}
    for mean in (False,True):
        cases = [runs[label('attached',mean,i)] for i in range(3)]
        for mode in MODES:
            print('attached',mean,mode,'later',np.round(np.mean([r[mode] for r in cases],axis=0),2))
            out = coverage[f'{mean}-{mode}'] = {age:persist(g,mean,age,mode) for age in AGES}
            print('210',out[210])
    (OUT/'pairs.json').write_text(json.dumps(dict(runs=runs,coverage=coverage),default=list,indent=2,allow_nan=False))


if __name__=='__main__':
    main()
