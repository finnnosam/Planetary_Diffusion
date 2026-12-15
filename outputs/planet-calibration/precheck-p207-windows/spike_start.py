"""Compact verified restarts for extreme primary and sibling prescribed Indian peaks."""
import argparse
import json

import numpy as np
from scripts.earth_windows import OUT, ROOT, forced, digest, advance, water, start
from scripts.earth_relief import install
from scripts.earth_event_atlas import coords, save
from scripts.earth_window_read import Regions
from scripts.earth_window_floor import local_metrics
from inversion import FOLDER


def setup(folder):
    sim,h,short = start()
    _,arm,i = folder.split('-')
    with np.load(FOLDER/f'initial-{i}.npz') as data:
        sim.mantle.measured[1] = data['field']
        sim.dyn = sim.mantle.topography(sim.t)
        install(sim,data['thick'],json.loads(str(data['fit']))['sea_m'])
        assert digest(sim.state())==str(data['signature'])
    if arm=='parent':
        sim.parent_frame = 'retain'
    return sim,h,short


def check(s,st,info,row,reg,src):
    t = int(-s.t)
    result = dict(**forced.monitor(s,st),sea=s.sea_level,water=water(s),**info)
    if t<250:
        result.update(forced.erosion_peak(s,st))
    assert result==row, (t,list(k for k,v in result.items() if row.get(k)!=v))
    if (src/f'{t:03}.npz').exists():
        with np.load(src/f'{t:03}.npz') as d:
            for key in ('elevation_m','continental'):
                np.testing.assert_array_equal(st[key],d[key])
            assert s.sea_level==float(d['sea'])
    if (src/f'local-{t:03}.npz').exists():
        with np.load(src/f'local-{t:03}.npz') as d:
            for key,k in [('z','elevation_m'),('dyn','dynamic_topography_m'),('c','continental'),
                          ('host','plate_id'),('sed','sediment_m'),('thick','crust_thickness_m')]:
                np.testing.assert_array_equal(st[k][reg.paths['world'][t]],d[key])


def collect(folder):
    src = OUT/folder
    out = src/'spike'
    out.mkdir(exist_ok=True)
    s,h,short = setup(folder)
    rows = list(map(json.loads,(src/'log.jsonl').read_text().splitlines()))
    reg = Regions(s.g)
    x,y = coords(s.g.xyz)
    hashes = {}
    samples = []
    peaks = []
    stops = (84,55) if folder.endswith('-1') else (80,)
    last = 46 if folder.endswith('-1') else 72
    for t in range(250,last-1,-1):
        info = {}
        if t<250:
            h,info = advance(s,h,short,t+1)
        st = s.state()
        check(s,st,info,rows[250-t],reg,src)
        hashes[t] = digest(st)
        if t in stops:
            forced.save_checkpoint(ROOT,out,s,h)
        z = s._surface[1]
        if t<250:
            i = int(z.argmax())
            j = int(s.z_last.argmax())
            peaks.append(dict(age=t,pre=j,post=i,z=z[i],before=s.z_last[i],earlier=s.z_last[j],
                              after=z[j],lon=x[i],lat=y[i],prelon=x[j],prelat=y[j],
                              area=s.g.area[z>8850].sum()/1.e12))
        for region,_,row in local_metrics(reg,t,z[reg.paths['world'][t]]):
            if region in ('Australia','Amazon','Parana','Europe'):
                samples.append(dict(age=t,region=region,sea=s.sea_level,**row))
        if t%20==0 or t in stops:
            print(folder,t,round(float(z.max())),flush=True)
    save(out/'peaks.csv',peaks)
    save(out/'regions.csv',samples)
    (out/'hashes.json').write_text(json.dumps(hashes))
    del s,h,st
    for t in stops:
        s,h = forced.resume(ROOT,t,out)
        assert digest(s.state())==hashes[t]
        h,info = forced.drive(s,h,ROOT/'stages',t)
        assert digest(s.state())==hashes[t-1]
        print(folder,'verified',t,flush=True)
        del s,h


def extend(folder):
    """Verify two extra post-event steps absent from the initial digest range."""
    src=OUT/folder
    out=src/'spike'
    hashes=json.loads((out/'hashes.json').read_text())
    rows=list(map(json.loads,(src/'log.jsonl').read_text().splitlines()))
    s,h=forced.resume(ROOT,55,out)
    reg=Regions(s.g)
    assert digest(s.state())==hashes['55']
    for t in range(54,45,-1):
        h,info=forced.drive(s,h,ROOT/'stages',t+1)
        st=s.state()
        check(s,st,info,rows[250-t],reg,src)
        value=digest(st)
        if str(t) in hashes:
            assert hashes[str(t)]==value
        hashes[str(t)]=value
        print(folder,t,'verified',flush=True)
    (out/'hashes.json').write_text(json.dumps(hashes))


if __name__=='__main__':
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument('cases',nargs='+')
    p.add_argument('--extend',action='store_true')
    args=p.parse_args()
    for name in args.cases:
        (extend if args.extend else collect)(name)
