"""Trace funded back-arc transfers on verified development prefixes and on a minimal graph."""
from pathlib import Path
from types import SimpleNamespace
from unittest.mock import patch
import json
import sys

import numpy as np

from planet_grid.paths import OUTPUTS
from planet_grid.sphere_graph import CubeSphere
from planet_tectonics.crust import CrustMixin
from planet_tectonics.params import SUBDUCTION
from planet_tectonics.plates import PlateSim
from scripts.preview_branch import check
sys.path.insert(0, str(Path(__file__).resolve().parents[1]/'precheck-p195-trapping'))
from free import arc_extension, arc_strips, summarize

BASE = OUTPUTS/'planet-calibration/sweep-20261212-212628/lake_fill_rule-exact'


def simple(thick, remaining, size, policy=None):
    sim = SimpleNamespace(
        seed=3, g=SimpleNamespace(size=4, area=np.array([1., 1., 1., size])*1.e10,
                                  nbr=np.array([[1], [0], [0], [1]])),
        p=dict(dt_myr=1., breakup_thick_m=10000., lithosphere=None),
        world={'cont': np.array([True, True, False, False])}, owner=np.array([0, 0, 1, 1]),
        owner_slot=np.array([0, 0, 1, 1]), plates=[SimpleNamespace(mask=np.array([True, True, False, False]))],
        _claim_idx=np.array([[0, 1, 3, 2]]), erosion_totals={}, margin_budget={},
        btype=np.full(4, SUBDUCTION), trench=np.zeros(4, bool),
        _upper_plate_rate=lambda src: (np.array([-.1, 0., 0., 0.]), np.array([2, -1, -1, -1]), np.full(4, 1e5)))
    if policy:
        sim.p['backarc_strip'] = policy
    change = CrustMixin._backarc_extension(sim, np.array([0, 0, -1, -1]), np.array([0., 250e3, 0., 0.]),
                                            np.array([30000., thick, 7000., 7000.]),
                                            np.array([30000., remaining, 7000., 7000.]))
    volume = -change@sim.g.area
    np.testing.assert_allclose(volume, sum(seg[2] for seg in sim.backarc_steps))
    return volume/sim.g.area[3], sim.backarc_rng.bit_generator.state


def trial(new):
    for t, left, size in [(10000.0001, 10000.0001, 1.), (30000., 15000., 1.),
                          (30000., 15000., .5), (30000., 30000., 1.), (30000., 30000., 2.)]:
        h, state = simple(t, left, size, 'any')
        print('start, remaining, area ratio, old thickness', t, left, size, h)
        if new:
            result, other = simple(t, left, size, 'breakup')
            print('new thickness', result)
            assert result == (h if h >= 10000. else 0.) and state == other


def prefix(seed):
    rows = []
    sim = PlateSim(CubeSphere(217), seed=seed,
                   params=dict(threads=2, lake_fill_rule='exact', backarc_strip='any'))
    extend, strips = sim._backarc_extension, sim._backarc_strips
    with patch.object(sim, '_backarc_extension', lambda *a: arc_extension(sim, extend, rows, *a)), \
            patch.object(sim, '_backarc_strips', lambda: arc_strips(sim, strips, rows)):
        for i in range(11):
            if i:
                sim.step()
            if i in (0, 10):
                with np.load(BASE/f'seed{seed}/snapshots/t{sim.t:+07.1f}.npz') as saved:
                    check(saved, sim.state(), seed)
    print('verified', seed, sum(r['already'] for r in rows), 'already continental')
    summarize(rows, sim.p['breakup_thick_m'])
    Path(__file__).with_name(f'seed{seed}.json').write_text(json.dumps(rows, allow_nan=False))


if __name__ == '__main__':
    trial('--test' in sys.argv)
    if '--prefix' in sys.argv:
        for seed in range(1001, 1007):
            prefix(seed)
