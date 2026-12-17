"""Shared fill diagnostics on ordinary Earth Start and generated rasters."""
import json
from unittest.mock import patch

from audit236 import OUT, ROOT, Observe, win, composition
from planet_grid.sphere_graph import CubeSphere
from planet_tectonics.plates import PlateSim
from scripts.historical_start import historical
from scripts.earth_relief import restore


def run(seed=0):
    if seed:
        s = PlateSim(CubeSphere(217),seed=seed,params={'threads':2})
    else:
        s,_ = historical(ROOT/'initial.npz',0)
        restore(ROOT,s)
    name = str(seed or 'earth')
    folder = OUT/name
    folder.mkdir(exist_ok=True,parents=True)
    obs = Observe()
    with patch.object(composition,'plate_holes',obs.watch), (folder/'history.jsonl').open('w') as log:
        for i in range(1,26):
            s.step()
            row = obs.write(s,folder,250-i)
            print(json.dumps(dict(age=250-i,water=win.water(s),**row)),file=log,flush=True)
            if i in (1,10,25):
                print(name,i,row,flush=True)


if __name__=='__main__':
    run()
    run(1001)
