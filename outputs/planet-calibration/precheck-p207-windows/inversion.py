"""Separate initial crust inference and its transient support in prescribed Earth."""
import argparse
from concurrent.futures import ProcessPoolExecutor
import json
import numpy as np

from planet_grid.fields import spectrum_field
from planet_tectonics.mantle import measured_power_air_m2
from scripts.earth_relief import continental_heights, sample, _solve, install
from scripts.earth_windows import ROOT,OUT,forced,Driven,reference,digest,water
from scripts.earth_event_atlas import read_earth
from scripts.historical_start import historical,SEED

FOLDER = OUT/'inversions'


def goal(sim):
    c = sim.world['cont']
    bare = sim.surface(sed=np.where(c,0.,sim.world['sed']))[0]
    earth = read_earth(250)
    rank = np.argsort(np.lexsort((bare[c],sample(earth,sim.g.xyz[c]))))
    return continental_heights(rank,sim.g.area[c],sim.g.area.sum(),earth)


def make(i):
    sim,_ = historical(ROOT/'initial.npz',0,sim_class=Driven)
    target = goal(sim)
    if i:
        with np.load(FOLDER/'initial-0.npz') as base:
            np.testing.assert_array_equal(target,base['target'])
        sim.mantle.measured[1] = spectrum_field(sim.g.xyz,measured_power_air_m2(),
                                                 np.random.default_rng([SEED,207,i]))
        sim.dyn = sim.mantle.topography(sim.t)
    c = sim.world['cont']
    thick,fit = _solve(sim,c,sim.g.area[c],target)
    if not i:
        with np.load(ROOT/'relief.npz') as data:
            np.testing.assert_array_equal(thick,data['thick'])
            assert fit['sea_m']==json.loads(str(data['diagnostics']))['sea_m']
    install(sim,thick,fit['sea_m'])
    water(sim)
    if not i:
        orig,_ = forced._restore_driver(ROOT)
        assert digest(sim.state())==digest(orig.state())
    np.savez_compressed(FOLDER/f'initial-{i}.npz',thick=thick,field=sim.mantle.measured[1],target=target,
                        fit=json.dumps(fit),z=sim._surface[1].astype('f4'),signature=digest(sim.state()))
    print('Initial inversion',i,'RMS',round(fit['rms_m'],2),'sea',round(fit['sea_m'],2),flush=True)


def run(job):
    from scripts.earth_window_branch import simulate
    i,mode = job

    def initialise(sim,hosts,out):
        with np.load(FOLDER/f'initial-{i}.npz') as data:
            if mode!='columns':
                sim.mantle.measured[1] = data['field']
                sim.dyn = sim.mantle.topography(sim.t)
            install(sim,data['thick'],json.loads(str(data['fit']))['sea_m'])
            if mode!='columns':
                assert digest(sim.state())==str(data['signature'])
            if mode=='parent':
                sim.parent_frame='retain'

    def sample_paths(sim,hosts,st,result,out):
        t = int(-sim.t)
        if t not in (250,240,210,200,199,190,130,90,51,40,30,20,10,0):
            return
        with np.load(OUT/'paths.npz') as paths:
            w = paths['world'][t]
        np.savez_compressed(out/f'local-{t:03}.npz',z=st['elevation_m'][w],c=st['continental'][w],
                            thick=st['crust_thickness_m'][w],dyn=st['dynamic_topography_m'][w],
                            sed=st['sediment_m'][w],sea=sim.sea_level,host=st['plate_id'][w])

    simulate(f'infer-{mode}-{i}',250,initialise=initialise,after=sample_paths,
             gates=False,keep=(250,210,200,199),stride=5,collect_maps=True)


if __name__=='__main__':
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument('actions',nargs='+',choices=['check','make','fade','columns','parent'])
    p.add_argument('--workers',type=int,default=6)
    p.add_argument('--first',type=int,default=1)
    p.add_argument('--last',type=int,default=6)
    args = p.parse_args()
    FOLDER.mkdir(exist_ok=True)
    if 'check' in args.actions:
        make(0)
    draws = range(args.first,args.last+1)
    with ProcessPoolExecutor(args.workers) as pool:
        if 'make' in args.actions:
            list(pool.map(make,draws))
        for mode in args.actions:
            if mode not in ('make','check'):
                list(pool.map(run,[(i,mode) for i in draws]))
