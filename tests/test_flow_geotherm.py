"""flow_geotherm 'transient' (pass 163, journal 224): thickened crust keeps the stretched geotherm of the column it was
and warms back by conduction; the crust flow reads that temperature."""
import numpy as np
import pytest

import planet_tectonics.plates as P
from planet_grid.sphere_graph import CubeSphere
from planet_tectonics import crust_flow as cf


@pytest.mark.parametrize('mode', ['sheet', 'channel'])
def test_a_warm_column_reads_the_steady_table(mode):
    p = {**P.PARAMS}
    assert cf.G_AXIS[-1] == 1.
    assert np.array_equal(cf.flux_table_g(p, mode)[:, :, -1, :], cf.flux_table(p, mode))


def test_unwarmed_thickening_keeps_thick_crust_stiff():
    tab = cf.flux_table_g({**P.PARAMS}, 'sheet')
    thick = cf.T_AXIS_KM >= 50
    assert np.all(np.diff(tab[thick], axis=2) > 0)     # a larger warm share: hotter, more flow
    i65 = int(np.flatnonzero(cf.T_AXIS_KM == 65)[0]); l150 = int(np.flatnonzero(cf.L_AXIS_KM == 150)[0])
    s = int(np.argmin(np.abs(cf.LOGS_AXIS+3)))
    ig = int(np.argmin(np.abs(cf.G_AXIS-40/65)))       # 40 km crust shortened to 65 km
    assert tab[i65, l150, -1, s]-tab[i65, l150, ig, s] > 3   # at least a thousandfold slower than the steady column


def test_default_is_steady_and_unknown_rule_raises():
    assert P.PARAMS['flow_geotherm'] == 'steady'
    with pytest.raises(ValueError):               # refused when the start composes the world
        P.PlateSim(CubeSphere(16), seed=1, params={'flow_geotherm': 'nope', 'threads': 1})


def test_transient_run_carries_cold_within_the_crust_and_keeps_the_ledger():
    g = CubeSphere(48)
    sim = P.PlateSim(g, seed=3, params={'flow_geotherm': 'transient', 'threads': 1})
    v0 = sim.continental_volume()
    for _ in range(12):
        sim.step()
    s = sim.state()
    c, T, cont = s['cold_m'], s['crust_thickness_m'], s['continental']
    assert c.max() > 1e3 and np.all(c >= 0) and np.all(c <= T+1e-3) and np.all(c[~cont] == 0)
    for pl in sim.plates:
        assert np.all(pl.cold >= 0) and np.all(pl.cold <= pl.thick+1e-3)
        assert np.all(pl.cold[~(pl.mask & pl.cont)] == 0)
    assert abs((sim.continental_volume()-v0)-sum(sim.ledger.values())) < 2e-3*v0


def test_steady_run_carries_no_cold():
    sim = P.PlateSim(CubeSphere(32), seed=3, params={'threads': 1})
    for _ in range(3):
        sim.step()
    assert 'cold_m' not in sim.state()
    assert all(not pl.cold.any() for pl in sim.plates)
