"""Compare inland rock types and mapped orogens with the Earth Start prior on common profiles."""
from pathlib import Path
import sys

import numpy as np

from planet_earth.bird import orogen_mask
from planet_earth.crust1 import C1, crust1_cell
from planet_grid.fields import nearest_nodes
from planet_grid.paths import DATA
from planet_grid.sphere_graph import CubeSphere
from planet_landscape.graph_landscape import distance_to
from planet_tectonics.lithosphere import CLASS_AGE_MA, start_ages, thickness_km
from planet_tectonics.params import PARAMS

sys.path.insert(0, str(Path(__file__).resolve().parent.parent/'precheck-p189-incoming'))
from incoming import OUT, offsets
from paths import ROOT
from association import check


def proxies(g):
    with np.load(ROOT/'thermal.npz') as f:
        cont, draw = f['cont'], f['zero']
    types = (C1/'CNtype1-1.txt').read_text().split()
    ages = np.array([CLASS_AGE_MA.get(code, np.nan) for code in types])[crust1_cell(g)]
    dist = distance_to(~cont, g.nbr, g.dist)[cont]
    prior = np.full(g.size, np.nan)
    prior[cont] = np.mean([thickness_km(start_ages(dist, np.full(len(dist), v)), PARAMS)
                           for v in (np.arange(20)+.5)/20], axis=0)
    stable = ~orogen_mask(g, DATA/'tectonicplates-master/GeoJSON/PB2002_orogens.json')
    valid = cont & np.isfinite(ages)
    assert np.isfinite(draw[valid]).all()
    return valid, dict(age=ages, stable=stable, prior=prior, draw=draw)


def main():
    g = CubeSphere(217)
    valid, fields = proxies(g)
    for key in ['sam', 'cam']:
        with np.load(OUT/f'{key}.npz') as p, np.load(OUT/f'{key}-reach.npz') as r:
            np.testing.assert_array_equal(p['step'], r['step'])
            w = p['length']
            block = (np.cumsum(w)-.5*w)//500
            targets = dict(depth=-p['profile'][:, 2, 0], dip=-p['profile'][:, 2, 1], reach=r['reach'])
            xyz = offsets(p['x'], p['normal'], np.arange(600, 1001, 50))
        sites = nearest_nodes(g, xyz.reshape(-1, 3)).reshape(len(w), -1)
        for cols in [sites, sites[:, :5], sites[:, 4:]]:
            ok = valid[cols]
            count = ok.sum(1)
            enough = count > cols.shape[1]/2
            print(key, cols.shape[1], 'sites', enough.sum(), 'profiles')
            for metric, y in targets.items():
                j = enough & np.isfinite(y)
                print(metric, j.sum(), round(w[j].sum()/w[np.isfinite(y)].sum(), 3))
                for name, field in fields.items():
                    x = np.where(ok, field[cols], 0.).sum(1)/np.maximum(count, 1)
                    print(name, np.round(check(x[j], y[j], w[j], block[j]), 3))


if __name__ == '__main__':
    main()
