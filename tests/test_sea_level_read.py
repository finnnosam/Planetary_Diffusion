"""Pass 136 (journal 193; Codex review, journal 192 finding 3): reading the plate state is a read. state() and
elevation() change nothing; the step ends with one committed solve; the committed map holds the water volume."""
import hashlib
import json

import numpy as np

from planet_grid.sphere_graph import CubeSphere
from planet_tectonics import plates as P


def _fingerprint(sim):
    """The physical state: world arrays, plate rasters and rotations, ownership, ledgers, stored sea level."""
    h = hashlib.md5()
    for k in sorted(sim.world):
        h.update(k.encode()); h.update(np.ascontiguousarray(sim.world[k]).tobytes())
    for pl in sim.plates:
        for k, v in sorted(vars(pl).items()):
            if isinstance(v, np.ndarray):
                h.update(f'{pl.id}.{k}'.encode()); h.update(np.ascontiguousarray(v).tobytes())
    h.update(sim.owner.tobytes())
    h.update(json.dumps(sim.erosion_totals, sort_keys=True, default=float).encode())
    h.update(np.float64(sim.sea_level).tobytes())
    return h.hexdigest()


def _sim(seed=5):
    return P.PlateSim(CubeSphere(48), seed=seed, params={'threads': 1})


def test_repeated_reads_are_equal_and_change_nothing():
    sim = _sim()
    for _ in range(3):
        sim.step()
    before = _fingerprint(sim)
    a, b = sim.state(), sim.state()
    for k, v in a.items():
        if isinstance(v, np.ndarray):
            assert np.array_equal(v, b[k], equal_nan=True), k
    assert a['sea_level_m'] == b['sea_level_m'] == np.float32(sim.sea_level)
    sim.elevation(); sim.surface()
    assert _fingerprint(sim) == before


def test_extra_reads_leave_the_trajectory_unchanged():
    runs = []
    for reads in (0, 1, 3):
        sim = _sim()
        prints = []
        for _ in range(4):
            for _ in range(reads):
                sim.state(); sim.elevation()
            sim.step()
            prints.append(_fingerprint(sim))
        runs.append(prints)
    assert runs[0] == runs[1] == runs[2]


def test_the_committed_map_holds_the_water_volume():
    sim = _sim(seed=3)
    for _ in range(3):
        sim.step()
    t, z, _ = sim._surface                               # the committed map, float64, relative to sea level
    assert t == sim.t
    held = float((np.clip(-z, 0., None)*sim.g.area).sum())
    residual = held-sim.p['water_volume_km3']*1e9
    assert abs(residual) <= 1e9, f'water residual {residual:.3e} m^3'
    st = sim.state()                                    # the read is that map
    assert np.array_equal(st['elevation_m'], z.astype(np.float32))
