"""Free Earth check with the same fitted columns and compact map history."""
import json
import sys
import numpy as np
from planet_grid.fields import equirect_nodes
from planet_reviews.atlas_terrain import reduce_grid
from scripts.earth_windows import ROOT, OUT as WINDOWS, AGES, water
from scripts.earth_relief import restore
from scripts.historical_start import historical
from scripts.plate_origins import monitor, erosion_peak
from check import OUT


def free(name):
    base = WINDOWS/('frame208-'+name)
    sim,_ = historical(ROOT/'initial.npz',0)
    restore(base,sim)
    with np.load(base/'250.npz') as src:
        np.testing.assert_array_equal(sim.state()['elevation_m'],src['elevation_m'])
    idx = equirect_nodes(sim.g,720)
    out = OUT/('free-'+name)
    out.mkdir()
    maps = []
    with (out/'log.jsonl').open('x') as log:
        for t in range(250,-1,-1):
            if t<250:
                sim.step()
            st = sim.state()
            row = dict(**monitor(sim,st),water=water(sim),sea=sim.sea_level)
            if t<250:
                row.update(erosion_peak(sim,st))
            if t>=249:
                ctrl = json.loads((base/'log.jsonl').read_text().splitlines()[250-t])
                assert all(v==ctrl[k] for k,v in row.items())
            print(json.dumps(row,allow_nan=False),file=log,flush=True)
            if t in AGES:
                maps.append(reduce_grid(st['elevation_m'][idx],4).astype('f4'))
                print(name,t,row['peak'],flush=True)
    np.savez_compressed(out/'atlas.npz',age=AGES,z=np.stack(maps))


if __name__=='__main__':
    free(sys.argv[1])
