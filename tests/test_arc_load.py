"""Pass 168. Supported arc crust is a part of total thickness."""
import numpy as np
import pytest

from planet_grid.sphere_graph import CubeSphere
from planet_tectonics.plates import PlateSim
from scripts.arc_trace import ArcTrace
from scripts.preview_surface import FrozenSurface
from scripts.simulate_plates import save_snapshot


def test_unsupported_combinations():
    for params in [dict(arc_load_rule='unknown'), dict(arc_load_rule='carry', water_load_rule='column'),
                   dict(arc_load_rule='carry', remap_rule='nearest')]:
        with pytest.raises(ValueError, match='arc_load_rule'):
            PlateSim(CubeSphere(16), params=params)


def test_basement_and_plate_partition(monkeypatch):
    from planet_tectonics import surface
    sim = PlateSim(CubeSphere(32), seed=7, params=dict(threads=1, arc_load_rule='carry'))
    w, p = sim.world, sim.p
    ix = np.flatnonzero(w['cont'])[:3]
    w['thick'][ix] = [20000., 42000., 54000.]
    w['arc_load'][ix] = 13000.
    w['sed'][ix] = 0.
    seen = []
    real = surface.displaced_surface

    def trace(base, height, mass, *args):
        seen.append((base[ix], height[ix]))
        return real(base, height, mass, *args)

    monkeypatch.setattr(surface, 'displaced_surface', trace)
    sim.surface()
    base, load = seen[0]
    np.testing.assert_array_equal(load, [13000., 13000., 16000.])
    dry = np.where(base >= 0, base, base*(1-p['rho_water']/p['rho_mantle']))+sim.sea_level
    scale = 1.-p['rho_crust']/p['rho_mantle']
    np.testing.assert_allclose((dry-p['cont_ref_elev_m'])/scale+p['cont_ref_thick_m']+load, w['thick'][ix])


def test_conversion_transport_and_replay(tmp_path):
    g = CubeSphere(48)
    params = dict(threads=1, arc_load_rule='carry')
    sim = PlateSim(g, seed=3, t0=-11., params=params)
    twin = PlateSim(g, seed=3, t0=-11., params=params)
    sim._arc_observer = ArcTrace()
    # Raise an oceanic province just above conversion for a deterministic event.
    for model in (sim, twin):
        for pl in model.plates:
            ocean = pl.mask & ~pl.cont & (g.xyz[:, 0] > .75)
            pl.thick[ocean] = 20100.
    v0 = sim.continental_volume()
    for _ in range(11):
        sim.step()
        twin.step()
        np.testing.assert_array_equal(sim.state()['elevation_m'], twin.state()['elevation_m'])
        for pl in sim.plates:
            assert np.all((pl.arc_load >= 0.) & (pl.arc_load <= pl.thick))
            assert not pl.arc_load[~(pl.mask & pl.cont)].any()
    assert sim._arc_observer.rows
    assert sim.world['arc_load'].max() > 1000.
    assert abs(sim.continental_volume()-v0-sum(sim.ledger.values())) < .002*v0
    st = sim.state()
    assert 'arc_load' not in st
    save_snapshot(tmp_path/'snapshots', sim, st)
    with np.load(tmp_path/'arc_load/t+0000.0.npz') as data:
        frozen = FrozenSurface(g, dict(st, arc_load=data['arc_load']), sim.p)
    _, _, peak = frozen.baseline(st, sim.loading_sea_level)
    assert peak < .1
