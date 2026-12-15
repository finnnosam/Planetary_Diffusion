"""Run the historical inversion and prescribed stages. Reuse pass 207 observers."""
import argparse
import json
from pathlib import Path
import sys
import numpy as np

from check import OUT
from scripts.earth_history import read_earth
from scripts.earth_relief import infer, install, save
from scripts.earth_window_branch import simulate
from scripts.earth_window_floor import Depth
from scripts.earth_windows import ROOT, reference, digest, water
from scripts.historical_start import Driven, historical


def run(name):
    sim, _ = historical(ROOT/'initial.npz', 0, sim_class=Driven)
    if name=='africa':
        tie = np.array(json.loads((OUT/'check.json').read_text())['africa']['matrix'])
        xyz = sim.g.xyz@tie.T
    elif name=='original':
        xyz = None
    else:
        xyz = np.load(OUT/f'{name}.npz')['xyz']
    thick, fit = infer(sim,read_earth(250),spatial=True,reference_xyz=xyz)
    install(sim,thick,fit['sea_m'])
    signature = digest(sim.state())
    print(name,fit,signature,water(sim),flush=True)
    if name=='original':
        assert signature==reference()['250']
        with np.load(ROOT/'relief.npz') as data:
            np.testing.assert_array_equal(data['thick'],thick)
        return
    assert fit['rms_m']<25
    del sim
    depth = Depth()

    def init(s,h,out):
        install(s,thick,fit['sea_m'])
        assert digest(s.state())==signature
        save(out,thick,fit)

    def after(s,h,st,row,out):
        depth(s,h,st,row,out)
        if s.t==0:
            w=depth.reg.paths['world'][0]
            np.savez_compressed(out/'floor-000.npz',z=s._surface[1][w],crust=s.world['thick'][w],
                                bulk=s._surface[2][w],cont=s.world['cont'][w],lith_age=-s.world['therm'][w])

    tag='frame208-'+name
    simulate(tag,250,initialise=init,after=after,gates=False,keep=(250,240,210,200,199,90,30),
             stride=2,collect_maps=True)
    sys.path.insert(0,str(Path(__file__).resolve().parents[1]/'precheck-p207-windows'))
    from crust import compare
    compare(tag)


if __name__=='__main__':
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument('names',nargs='+')
    for label in p.parse_args().names:
        run(label)
