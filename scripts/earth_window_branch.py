"""One diagnostic branch of a verified, checkpointed prescribed Earth history."""
import json
from contextlib import nullcontext
from pathlib import Path

import numpy as np

from planet_reviews.atlas_terrain import reduce_grid
from scripts.earth_window_belt import Belt
from scripts.earth_window_read import Regions, Steps, instrument
from scripts.earth_event_atlas import save
from scripts.earth_windows import AGES, CACHE, OUT, ROOT, forced, reference, digest, water, advance, start


def departure(age, *, folder=CACHE):
    """Validate the actual starting state against the uninterrupted history."""
    if age==250:
        sim, hosts, short = start()
    else:
        sim,hosts = forced.resume(ROOT,age,folder)
        short = None
    if digest(sim.state())!=reference()[str(age)]:
        raise ValueError(f'Departure at {age} Ma does not reproduce the control')
    return sim,hosts,short


def simulate(name, age, until=0, *, initialise=None, before=None, after=None, observer=Steps,
             stages=nullcontext, belt=False, gates=True, keep=(), folder=CACHE,
             stride=1, expect=None, collect_maps=False):
    """Log per-step bounds and metrics. A map is one committed native elevation and mask."""
    if Path(name).name!=name or name in ('','.','..'):
        raise ValueError(name)
    sim,hosts,short = departure(age,folder=folder)
    out = OUT/name
    out.mkdir(exist_ok=False)
    reg = Regions(sim.g)
    if initialise:
        initialise(sim,hosts,out)
    readings,profiles,images = [],[],[]
    transects = Belt(sim.g) if belt else None
    with stages(),(out/'log.jsonl').open('x') as log:
        for t in range(age,until-1,-1):
            info = {}
            if t<age:
                instrument(sim,observer)
                if before:
                    before(sim,hosts,t+1)
                hosts,info = advance(sim,hosts,short,t+1)
            st = sim.state()
            if expect and digest(st)!=expect[str(t)]:
                raise ValueError(f'{name} differs from control at {t} Ma')
            result = dict(**forced.monitor(sim,st),sea=sim.sea_level,water=water(sim),**info)
            if t<age:
                result.update(forced.erosion_peak(sim,st))
                if belt:
                    transects.add(sim,hosts,st,name)
            if after:
                after(sim,hosts,st,result,out)
            print(json.dumps(result,allow_nan=False),file=log,flush=True)
            if result['minimum']<=0:
                raise ValueError('Nonpositive crust')
            if t in (age,until) or t in keep or t%stride==0:
                readings.extend(reg.read(sim,st,gates=gates))
            if t in AGES or t==until:
                profiles.extend(reg.profiles(sim,st,name))
                if collect_maps:
                    images.append((t,reduce_grid(st['elevation_m'][reg.idx],4).astype('f4')))
            if t in keep or t==until:
                np.savez_compressed(out/f'{t:03}.npz',elevation_m=st['elevation_m'],
                                    continental=st['continental'],sea=sim.sea_level)
            if t%10==0 or t==until:
                print(name,t,'Ma',round(result['peak']),round(result['sea'],2),flush=True)
    save(out/'regions.csv',readings)
    if profiles:
        save(out/'profiles.csv',profiles)
    if belt:
        transects.write(out,age)
    if images:
        np.savez_compressed(out/'atlas.npz',age=[t for t,z in images],z=np.stack([z for t,z in images]))
    return out
