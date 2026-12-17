"""Free-motion controls. Earth Start uses the shared relief, without prescribed stages."""
import json
import sys
from unittest.mock import patch
from replay237 import Monitor, composition, OUT, ROOT
from planet_grid.sphere_graph import CubeSphere
from planet_tectonics.plates import PlateSim
from scripts.historical_start import historical
from scripts.earth_relief import restore


def run(seed,arm,years=25):
    options = dict(claim_rule=arm,threads=2)
    if seed:
        s = PlateSim(CubeSphere(64),seed=seed,params=options)
    else:
        s,_ = historical(ROOT/'initial.npz',0,options)
        restore(ROOT,s)
    m = Monitor(s)
    folder = OUT/'free'
    folder.mkdir(exist_ok=True,parents=True)
    with patch.object(composition,'plate_holes',m.holes), (folder/f'{arm}-{seed}.jsonl').open('w') as log:
        for i in range(years):
            m.reset()
            s.step()
            print(json.dumps(dict(age=249-i,**m.stats())),file=log,flush=True)
        print(arm,seed,i+1,flush=True)


if __name__=='__main__':
    for seed in map(int,sys.argv[2:]):
        run(seed,sys.argv[1])
