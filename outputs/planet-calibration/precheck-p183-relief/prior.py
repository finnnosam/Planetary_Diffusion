"""Pair the same future random background with the ordinary and ensemble-mean first knot."""
from concurrent.futures import ProcessPoolExecutor
import json
import sys
from pathlib import Path
import numpy as np
from scripts.earth_relief import infer, install, save
from scripts.earth_start import comparison, start_warnings
from scripts.earth_history import read_earth
from scripts.historical_start import historical, Driven
from history import (OUT, AGES, controls, Columns, check, drive, rotations, prescribe, HISTORY,
                     monitor, equirect_nodes, reduce_grid, restored)

sys.path.append(str(Path(__file__).resolve().parents[1]/'precheck-p180-lowlands'))
from priors import redraw

JOBS = [('attached',False,i) for i in (1,2)]+[('attached',True,i) for i in range(3)]+[('original',True,0)]


def label(name,mean,draw):
    if not mean and draw==0:
        return name
    return f"{name}-{'mean' if mean else 'ordinary'}-{draw}"


def initialize(name,mean,draw,folder):
    root = controls(name)[0]
    if mean:
        s,meta = historical(root/'initial.npz',0,sim_class=Driven,slabs=root/'slabs.npz')
        m = s.mantle
        i, = np.flatnonzero(m.knots_t==-250)
        assert m.knots_t[i+1]==-210 and m.t0<=-290
        future = m._knots_at(m.unplaced,-210)
        m.unplaced[i] = np.zeros_like(m.unplaced[i])
        np.testing.assert_allclose(m._knots_at(m.unplaced,-210),future,atol=1.e-9)
        s.dyn = m.topography(s.t)
        s.commit_surface()
        thick,fit = infer(s,read_earth(250),spatial=True)
        install(s,thick,fit['sea_m'])
        save(folder,thick,fit)
    else:
        s,meta = restored(root,None,True)
        fit = json.loads((root/'initial.json').read_text())['relief']
    if draw:
        redraw(s.mantle,draw,True)
    return s,meta,fit


def run(job):
    name,mean,draw = job
    folder = OUT/label(*job)
    folder.mkdir()
    s,meta,fit = initialize(name,mean,draw,folder)
    ids = meta['initial_ids']
    hosts = dict(zip(ids,s.plates,strict=True))
    first = rotations(ids)
    idx = equirect_nodes(s.g,720)
    observer = Columns(s)
    with (folder/'history.jsonl').open('x') as f:
        for i in range(41):
            age = 250-i
            if 0<i<=10:
                q = prescribe(s,first[i-1])
                s.step()
                np.testing.assert_allclose([p.Q for p in s.plates],q,rtol=0,atol=1.e-8)
            elif i>10:
                hosts,_ = drive(s,hosts,HISTORY/'stages',age+1)
            observer.prune()
            st = s.state()
            row = dict(**monitor(s,st),sea=s.sea_level,water=check(s))
            assert row['minimum']>0
            if age in AGES:
                observer.save(folder)
            if age in AGES or not i:
                m = reduce_grid(st['elevation_m'][idx],4)
                row['atlas'] = comparison(read_earth(age),m)['1']
                if not i:
                    row['warnings'] = start_warnings(row['atlas'],fit)
                    np.save(folder/'start.npy',st['elevation_m'])
                if age==210:
                    np.save(folder/'future.npy',s.mantle._knots_at(s.mantle.unplaced,s.t))
                print(folder.name,age,round(row['peak']),row.get('warnings',''),flush=True)
            print(json.dumps(row,allow_nan=False),file=f,flush=True)


if __name__=='__main__':
    with ProcessPoolExecutor(6) as pool:
        list(pool.map(run,JOBS))
