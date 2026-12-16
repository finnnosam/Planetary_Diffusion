"""Compare the pass 214 physical control to both crossing rules at all 30 map dates."""
import argparse
import csv
import json
from pathlib import Path

import numpy as np
from audit import BASE, ROOT, OUT, OUTPUTS, Edges, CubeSphere, reference, near, write
from branch import compare, scores
from planet_grid.fields import equirect_nodes
from planet_reviews.atlas_terrain import readings, reduce_grid
from scripts.earth_motion import integrity, coverage
from scripts.earth_frame import comparison_maps
from scripts.earth_history import AGES, COLORS, LINK, encode, read_earth, turnover
from scripts.earth_event_atlas import endpoint

ARMS = {'previous':BASE,'material':'material-215-full','burial':'burial-215-full'}
P = ROOT/'physical'


def records(folder):
    log = [json.loads(line) for line in (P/folder/'history.jsonl').read_text().splitlines()]
    rec = json.loads((P/folder/'response.json').read_text())
    assert len(rec)==len(log)==251 and all(r['age']==-s['t'] for r,s in zip(rec,log))
    return log,rec


def summary(log,rec):
    info = integrity(log)
    amount = sum(r['supply'].get('supplied_kg',0) for r in rec)
    np.testing.assert_allclose(amount,rec[-1]['deposited'],rtol=1e-10)
    stats = dict(peak=info['peak_m'], peak_ma=-max(log,key=lambda r:r['peak'])['t'],
                 before_erosion=info['before_erosion'],minimum=info['min_m'],coverage=coverage(log),
                 late_rms=np.mean([r['rms'] for r in rec[-41:]]), today_rms=rec[-1]['rms'])
    for window in (250,100,40):
        rows = rec[-window:]
        sub = {}
        for k in ('removed_kg','matched_kg','supplied_kg','removed','matched',
                  'last_free','first_hidden','while_hidden','at_removal'):
            sub[k] = sum(r['supply'].get(k,0) for r in rows)
        sub['pct'] = 100*sub['matched_kg']/sub['removed_kg']
        np.testing.assert_allclose(sub['supplied_kg'],rows[-1]['deposited']-rec[-window-1]['deposited'],rtol=1e-10)
        stats[str(window)] = sub
    return stats


def stage_signature(log):
    return [(r.get('reference_plates'),r.get('network_pct'),r.get('created'),
             [x[0] for x in r.get('retired',[])]) for r in log]


def timeline(log,rec):
    result = []
    for s,r in zip(log,rec,strict=True):
        a = r['supply']
        m = a.get('removed_kg',0)
        result.append(dict(age=r['age'],rms=r['rms'],input=r['deposited']/1.e21,
                           located=100*a['matched_kg']/m if m else None,
                           removed=m/1.e18,matched=a.get('matched_kg',0)/1.e18,
                           peak=s['peak'],sea=s['sea'],land=100*s['land']))
    return result


def build(ages):
    complete = ages == AGES
    OUT.mkdir(exist_ok=True)
    stats,series = {},{}
    if complete:
        control,base = records(BASE)
        for name,folder in ARMS.items():
            log,rec = records(folder)
            assert stage_signature(control)==stage_signature(log)
            assert control[0]['params_effective']==log[0]['params_effective']
            assert [r['hash'] for r in base[:11]]==[r['hash'] for r in rec[:11]]
            stats[name] = summary(log,rec)
            series[name] = timeline(log,rec)
            print(name,stats[name]['peak'],stats[name]['250']['pct'],stats[name]['late_rms'])
        (OUT/'summary.json').write_text(json.dumps(stats,indent=2,allow_nan=False))
        write('history.csv',[dict(run=k,**r) for k,rows in series.items() for r in rows])
    e3 = list(csv.DictReader((OUTPUTS/'earth-mantle-207/supply-e3.csv').open()))
    # The flux for an arrival is integrated over the preceding one Myr stage.
    assert [int(r['age']) for r in e3] == list(range(250,-1,-1))
    reconstructed = [0.,*np.cumsum([float(r['kg'])/1.e21 for r in e3[:-1]])]
    g = CubeSphere(217)
    idx = equirect_nodes(g,720)
    e = Edges(g)
    frames, terrain, boundaries = [],[],[]
    maps = [read_earth(t) for t in ages]
    for t, raw, (aligned,angle) in zip(ages,maps,comparison_maps(ages,maps),strict=True):
        target, _, lines = reference(g,t)
        f = dict(age=t,raw=encode(raw),aligned=encode(aligned),angle=angle)
        for name,folder in [('earth',None),*ARMS.items()]:
            if name=='earth':
                z = raw
            else:
                with np.load(P/folder/f'{t:03}.npz') as snap:
                    assert snap['time_myr']==-t
                    z = reduce_grid(snap['elevation_m'][idx],4)
                    owner = snap['plate_id']
                    ids = e.trace(owner)
                    row = compare(e,g,target,owner)
                    row.update(scores(lines[:,3],near(g,lines[:,:3],e.mid[ids]),'source'))
                    boundaries.append(dict(age=t,run=name,**row))
                f[name] = dict(map=encode(z),native=100-turnover(z>0,raw>0),
                               overlap=100-turnover(z>0,aligned>0),far=max(0.,100-row['sim_within250']))
            for view,metrics in readings(z).items():
                terrain.append(dict(age=t,run=name,view=view,**{k:metrics[k] for k in
                                ('land_pct','median_m','above_1km_pct_land','dry_step_m','enclosed')},
                                native_raw_overlap=100-turnover(z>0,raw>0),aligned_raw_overlap=100-turnover(z>0,aligned>0)))
        frames.append(f)
        print(t, *(round(f[k]['overlap'],1) for k in ARMS),flush=True)
    if complete:
        endpoint(g,{name:P/folder/'000.npz' for name,folder in ARMS.items()},OUT)
        write('terrain.csv',terrain)
        write('boundaries.csv',boundaries)
    page = Path(__file__).with_name('viewer.html').read_text(encoding='utf8')
    payload = json.dumps(dict(frames=frames,series=series,e3=reconstructed,colors=COLORS),
                         separators=(',',':'),allow_nan=False)
    (OUT/('index.html' if complete else 'preview.html')).write_text(
        page.replace('@@DATA@@',payload).replace('@@LINK@@',LINK),encoding='utf8')


if __name__ == '__main__':
    parser=argparse.ArgumentParser()
    parser.add_argument('--preview',action='store_true')
    build([250,200,150] if parser.parse_args().preview else AGES)
