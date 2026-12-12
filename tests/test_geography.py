"""The geography review (planet_reviews.geography, journal 149): the target measures on a small cube with a known map."""
import json

import numpy as np

from planet_grid.sphere_graph import CubeSphere
from planet_reviews import geography as geo


def _map(g):
    """A round continent of 50 degrees radius at 600 m, its inner 25 degrees at 100 m, one lake node inside, one
    one-node island in the ocean."""
    c = np.array([0., 0., 1.])
    ang = np.degrees(np.arccos(np.clip(g.xyz@c, -1, 1)))
    z = np.where(ang < 50., 600., -3000.)
    z[ang < 25.] = 100.
    lake = int(np.argmin(np.abs(ang-12.)))
    z[lake] = -50.
    far = np.where(ang > 120.)[0]
    island = int(far[0])
    z[island] = 50.
    return z, lake, island


def test_measures_on_a_known_map():
    g = CubeSphere(48)
    z, lake, island = _map(g)
    m = geo.Geo(g).measures(z)
    land = z > 0
    assert abs(m['land']-g.area[land].sum()/g.area.sum()) < 1e-12
    assert m['holes'] == 1 and m['islands'] == 1
    assert 0 < m['lowflat4'] < m['dry4'] <= 100
    assert m['low200'] > 0 and m['far300'] > 0
    assert 0 < m['low_far300'] <= 100
    # The lake is not the main water body: it makes a coast for far300 but not for far300_sea.
    assert m['far300_sea'] > m['far300']
    water = z <= 0
    assert abs(m['shelf200']-100*g.area[lake]/g.area[water].sum()) < 1e-9
    assert abs(m['coast_step']-3600.) < 1e-9          # most shore edges: 600 m land beside -3,000 m sea
    z2 = z.copy()
    z2[lake] = 100.                                     # fill the lake: no hole, fewer crossings
    m2 = geo.Geo(g).measures(z2)
    assert m2['holes'] == 0 and m2['crossings'] < m['crossings']
    assert abs(m2['far300_sea']-m2['far300']) < 1e-12 and m2['shelf200'] == 0


def test_sweep_folder_reads_its_arms_control_first(tmp_path):
    g = CubeSphere(217)
    z, _, _ = _map(g)
    for arm in ('b-arm', 'a-control'):
        for s in (1, 2):
            d = tmp_path/'sw'/arm/f'seed{s}'/'snapshots'
            d.mkdir(parents=True)
            for t in (-10., -5., 0.):
                np.savez(d/f't{t:+07.1f}.npz', elevation_m=(z+(5. if arm == 'b-arm' else 0.)).astype(np.float32))
    assert [p.split('/')[-1].split('\\')[-1] for p in geo.expand_arms([str(tmp_path/'sw')], 'a-control')] == \
        ['a-control', 'b-arm']
    out = tmp_path/'geo.json'
    geo.main([str(tmp_path/'sw'), '--control', 'a-control', '--window', '10', '--json', str(out)])
    r = json.loads(out.read_text())
    assert set(r) >= {'a-control', 'b-arm'}
    assert set(r['a-control']) == {'seed1', 'seed2'} and r['a-control']['seed1']['n_window'] == 3


def test_marine_reading_fills_inland_pits_only():
    """The marine-water reading (journal 170): an inland pit whose spill point stands above sea level reads at its
    spill level (land); water joined to the deep ocean below sea level, and the deep ocean itself, stay as they are."""
    g = CubeSphere(48)
    z, lake, island = _map(g)
    c = np.array([0., 0., 1.])
    ang = np.degrees(np.arccos(np.clip(g.xyz@c, -1, 1)))
    inlet = np.where((ang > 47.) & (ang < 50.))[0][0]        # a shore node of the 600 m ring cut to -20 m: open sea
    z[inlet] = -20.
    zm, filled = geo.marine_surface(z, g)
    # the pit lies in the 100 m interior, itself rimmed by the 600 m ring: its spill level is the rim
    assert filled[lake] and abs(zm[lake]-600.) < 1e-9 and filled.sum() == 1
    assert zm[inlet] == -20. and not filled[inlet]
    ocean = z < -1000.
    assert np.array_equal(zm[ocean], z[ocean]) and zm[island] == z[island]
    m, mm = geo.Geo(g).measures(z), geo.Geo(g).measures(zm)
    assert m['holes'] >= 1 and mm['holes'] == m['holes']-1
    assert mm['land'] > m['land']
    flat = np.where(ang < 50., 300., 200.)                     # no deep ocean and no water: unchanged
    assert np.array_equal(geo.marine_surface(flat, g)[0], flat)


def test_marine_reading_is_in_the_json(tmp_path):
    g = CubeSphere(217)
    z, _, _ = _map(g)
    d = tmp_path/'arm'/'seed1'/'snapshots'
    d.mkdir(parents=True)
    for t in (-5., 0.):
        np.savez(d/f't{t:+07.1f}.npz', elevation_m=z.astype(np.float32))
    out = tmp_path/'geo.json'
    geo.main([str(tmp_path/'arm'), '--window', '5', '--json', str(out)])
    r = json.loads(out.read_text())['arm']['seed1']
    assert set(r) >= {'end', 'window', 'end_marine', 'window_marine'}
    assert r['end']['holes'] == 1 and r['end_marine']['holes'] == 0


def test_connected_land_bands_and_ice_exclusion():
    g = CubeSphere(217)
    # A five-cell line, then a separate pair on the other side. Use actual cell areas.
    i = np.argmax(g.xyz[:, 0])
    line = [i]
    for _ in range(4):
        nbr = g.nbr[line[-1]]
        line.append(nbr[g.xyz[nbr, 1].argmax()])
    j = np.argmin(g.xyz[:, 0])
    pair = [j, g.nbr[j, 0]]
    z = np.full(g.size, -10.)
    z[line] = [100., 199., 100., 50., 200.]
    z[pair] = [2000., 4000.]
    land = z > 0
    land[line[2]] = False
    m = geo.connected_land(z, land, g)
    assert np.isclose(m['small_islands'], 100.)
    assert np.isclose(m['largest_low'], g.area[line[:2]].sum()/1e12)
    assert np.isclose(m['largest_high2'], g.area[pair].sum()/1e12)
    assert np.isclose(m['largest_high4'], g.area[pair[1]]/1e12)
    assert np.isclose(m['high2'], 100.*g.area[pair].sum()/g.area[land].sum())
    assert np.isclose(m['high4'], 100.*g.area[pair[1]]/g.area[land].sum())
    # Broad land with no high ground or islands.
    m = geo.connected_land(np.ones(g.size), np.ones(g.size, bool), g)
    assert m['small_islands'] == m['high2'] == m['largest_high4'] == 0.
    assert np.isclose(m['largest_low'], g.area.sum()/1e12)


def test_ring_extrema_match_four_neighbourhood_reductions():
    g = CubeSphere(16)
    nb = geo.Geo(g).nb
    rng = np.random.default_rng(265)
    z = rng.normal(size=g.size)
    valid = rng.random(g.size) > .99
    lo, hi, ok = z, z, ~valid
    for _ in range(4):
        lo, hi, ok = lo[nb].min(1), hi[nb].max(1), ok[nb].all(1)
    got = geo._ring_extrema(z, ~valid, nb, 4)
    for v, expected in zip(got, (lo, hi, ok)):
        np.testing.assert_array_equal(v, expected)
