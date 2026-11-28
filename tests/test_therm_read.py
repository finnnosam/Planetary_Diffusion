"""therm_read (pass 114, journal 159): how the composition reads the lithosphere's thermal age under remap_rule 'overlap'.

'remap' (as built) takes the nine-point mean age; every world node whose age changes writes that mixed value back to its
nearest plate node, which ratchets the continent's mean L (pass 113, journal 158: +60.8 km over 250 Myr). 'nearest'
reads the age at the nearest plate node, so a write-back returns the parcel's own age and mixing is zero."""
import numpy as np
import pytest

from planet_grid import fields
from planet_grid.sphere_graph import CubeSphere
from planet_tectonics import plates as P


def _moved(therm_read, seed=3):
    g = CubeSphere(48)
    sim = P.PlateSim(g, seed=seed, params={'erosion': False, 'mantle': False, 'water_volume_km3': None,
                                           'remap_rule': 'overlap', 'therm_read': therm_read})
    for _ in range(6):
        sim.state()
        sim.step()
    sim.state()
    for pl in sim.plates:
        pl.Q = fields.rotation(pl.axis, pl.speed*1e-2*1e6/g.radius)@pl.Q
    sim.t += 1.
    idx, claimed = sim._claims()
    sim._world_from(idx, claimed, record=True)
    sim.new_continent = np.zeros(g.size, bool)
    sim.p['hidden_steps'] = 10**9                   # nothing consumed: no collision volume in the isolated update
    return sim, idx


def test_default_and_bad_setting():
    assert P.PARAMS['therm_read'] == 'nearest'           # since pass 115 (journal 161); 'remap' as built
    sim, idx = _moved('remap')
    sim.p['therm_read'] = 'mean'
    with pytest.raises(ValueError):
        sim._world_from(*sim._claims())


def test_nearest_reads_the_nearest_node_and_remap_mixes():
    """The same state composed under both settings: 'nearest' gives each world node exactly its nearest plate node's
    age, 'remap' a mix; every other field is the same."""
    sim, idx = _moved('nearest')
    claimed = sim._claims()[1]
    out = {}
    for tr in ('remap', 'nearest'):
        sim.p['therm_read'] = tr
        sim._world_from(idx, claimed, record=True)
        out[tr] = {k: v.copy() for k, v in sim.world.items()}
    exp = np.full(sim.g.size, np.nan)
    for k, pl in enumerate(sim.plates):
        ws = np.flatnonzero((sim.owner_slot == k) & ~sim.new_crust)
        exp[ws] = pl.therm[idx[k, ws]]
    f = np.isfinite(exp)
    assert f.sum() > 100
    th = out['nearest']['therm']
    assert np.array_equal(np.isfinite(th[f]), np.ones(f.sum(), bool))
    assert np.array_equal(th[f], exp[f])                 # exactly the nearest node's age
    thr = out['remap']['therm']
    fr = f & np.isfinite(thr)
    assert np.abs(thr[fr]-exp[fr]).max() > 1.            # the as-built read mixes neighbouring ages
    for k in ('cont', 'thick', 'born', 'orog', 'sed', 'rock'):   # the other fields keep their read
        assert np.array_equal(out['nearest'][k], out['remap'][k], equal_nan=k != 'cont')


def test_write_back_without_an_event_leaves_the_age():
    """Every world node flagged as changed, but no event changes an age: under 'nearest' every plate node keeps its
    thermal age exactly; under 'remap' the write-back alone moves ages (the defect pass 113 measured)."""
    moved = {}
    for tr in ('remap', 'nearest'):
        sim, idx = _moved(tr)
        sim._thermal_resets = lambda collided, g=sim.g: np.zeros(g.size, bool)
        sim.therm_changed[:] = True
        before = [pl.therm.astype(np.float64).copy() for pl in sim.plates]
        sim._update_rasters(np.zeros(sim.g.size), idx, None, None)
        d = 0.
        for pl, b in zip(sim.plates, before):
            live = pl.mask & np.isfinite(b) & np.isfinite(pl.therm)
            d = max(d, float(np.abs(pl.therm[live].astype(np.float64)-b[live]).max(initial=0.)))
        moved[tr] = d
    assert moved['nearest'] == 0.
    assert moved['remap'] > 1.
