"""Repeat the first ten steps and retain native maps and plate-centred sampling paths."""
from concurrent.futures import ProcessPoolExecutor
import json
from pathlib import Path

import numpy as np
from planet_grid.fields import equirect_nodes, nearest_nodes
from planet_landscape.graph_landscape import distance_to
from planet_reviews.atlas_terrain import reduce_grid
from planet_reviews.geography import marine_surface
from planet_tectonics.lithosphere import elevation_term, water_loaded_term
from scripts.earth_replay import restored, rotations, prescribe
from scripts.plate_origins import monitor

BASE = Path('outputs/earth-start-179')
OUT = Path('outputs/earth-lowlands-180')
PAIRS = [(name, mode) for name in ('control', 'exchange') for mode in ('free', 'prescribed')]
TERMS = ('reference', 'crust', 'sediment', 'thermal', 'mantle', 'water')


def parts(s):
    """Symmetric split of crust and sediment deflection at the actual committed loading state."""
    w, c = s.world, s.world['cont']
    assert not s._continuous_mantle() and s.p['lithosphere'] == 'thermal_age'
    normal = np.where(c, s.p['cont_ref_thick_m'], w['thick'])
    clean = np.where(c, 0., w['sed'])
    sea, dyn = s.sea_level, s.dyn

    def base(thick, sed):
        z, _, level = s.surface(thick, sed)
        return z+level

    try:
        s.sea_level = s.loading_sea_level
        s.p['lithosphere'] = 'none'
        s.dyn = np.zeros_like(dyn)
        neutral = base(normal, clean)
        crust = base(w['thick'], clean)
        cover = base(normal, w['sed'])
        full = base(w['thick'], w['sed'])
    finally:
        s.p['lithosphere'] = 'thermal_age'
        s.dyn = dyn
        s.sea_level = sea
    dl = np.where(c, elevation_term(s.t-w['therm'], s.p), 0.)
    terms = dict(reference=neutral, crust=((crust-neutral)+(full-cover))/2,
                 sediment=((cover-neutral)+(full-crust))/2,
                 thermal=water_loaded_term(full, dl, s.p, dyn, s.loading_sea_level),
                 mantle=dyn, water=np.full_like(full, -sea))
    np.testing.assert_allclose(sum(terms.values()), s._surface[1], atol=.01, rtol=0)
    return terms


def track(s, owner):
    """Each initial centre stays on its original plate. Reject changes of ownership at read time."""
    j = np.full(s.g.size, -1, int)
    for pl in s.plates:
        pick = owner == pl.id
        if pick.any():
            j[pick] = nearest_nodes(s.g, s.g.xyz[pick]@pl.Q.T)
    good = (j >= 0) & (s.owner[j] == owner) & s.world['cont'][j]
    return j, good


def run(pair):
    name, mode = pair
    root = BASE/name
    path = OUT/f'{name}-{mode}'
    path.mkdir()
    s, meta = restored(root, None, mode == 'prescribed')
    expected = np.load(root/f'{mode}.npy')
    info = json.loads((root/f'{mode}.json').read_text())
    stages = rotations(meta['initial_ids']) if mode == 'prescribed' else None
    g = s.g
    index = equirect_nodes(g, 720)
    owner = s.owner.copy()
    for i in range(11):
        if i:
            if stages:
                q = prescribe(s, stages[i-1])
            s.step()
            if stages:
                np.testing.assert_allclose([pl.Q for pl in s.plates], q, atol=1e-8, rtol=0)
        st = s.state()
        z = s._surface[1]
        row = monitor(s, st)
        assert row['peak'] <= 8850 and row['minimum'] > 0
        assert all(info[i][k] == val for k, val in row.items()) and info[i]['sea'] == s.sea_level
        np.testing.assert_array_equal(reduce_grid(st['elevation_m'][index], 4), expected[i])
        assert s.p['water_volume_km3'] == 1.335e9
        np.testing.assert_allclose(np.maximum(-z, 0)@g.area/1e9, 1.335e9, rtol=1e-6)
        j, good = track(s, owner)
        c = s.world['cont']
        inside = c & (distance_to(~c, g.nbr, g.dist, 301e3) >= 300e3)
        extra = parts(s) if i in (0, 5, 10) else {}
        if extra:
            extra.update(thick=s.world['thick'], sed=s.world['sed'], born=s.world['born'], owner=s.owner)
        np.savez(path/f'{i}.npz', j=j, good=good, cont=c, inside=inside, z=z,
                 marine=marine_surface(z, g)[0], sea=s.sea_level, **extra)
        print(name, mode, i, round(s.sea_level, 2), flush=True)


if __name__ == '__main__':
    OUT.mkdir()
    with ProcessPoolExecutor(4) as pool:
        list(pool.map(run, PAIRS))
