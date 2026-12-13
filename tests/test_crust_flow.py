"""The crust flow from a measured rheology (planet_tectonics.crust_flow; journal 109)."""
import numpy as np
import pytest

import planet_tectonics.plates as P
from planet_grid.sphere_graph import CubeSphere
from planet_tectonics import crust_flow as cf


def _p(rule):
    return {**P.PARAMS, 'crust_flow_rule': rule}


def _kappa(tab, T_km, L_km, grad):
    S = (1-P.PARAMS['rho_crust']/P.PARAMS['rho_mantle'])*grad
    return 10**cf._interp(tab, cf.T_AXIS_KM, cf.L_AXIS_KM, cf.LOGS_AXIS, T_km, L_km, np.log10(S))/grad


def test_geotherm_matches_earths_cratons_and_heats_thick_crust():
    p = P.PARAMS
    qm, q0, tm = cf.moho_state(40e3, 178e3, p)   # a craton: Jaupart & Mareschal 1999, Moho 10-15, surface ~40-45 mW/m^2
    assert 10e-3 <= qm <= 20e-3 and 38e-3 <= q0 <= 55e-3 and 400 < tm < 550
    _, _, t60 = cf.moho_state(60e3, 140e3, p)
    _, _, t40 = cf.moho_state(40e3, 140e3, p)
    assert t60 > t40+200                            # thickening by pure shear heats the base
    _, _, thin = cf.moho_state(40e3, 100e3, p)
    assert thin > t40                               # a thin lithosphere heats it too
    # bulk heat production of a 40 km crust inside Jaupart et al. 2016's 0.65-0.87 uW/m^3
    sh = p['lower_crust_share']
    assert .65e-6 <= p['flow_heat_upper_w_m3']*(1-sh)+p['flow_heat_lower_w_m3']*sh <= .87e-6


@pytest.mark.parametrize('rule', ['channel', 'sheet'])
def test_flux_rises_with_thickness_and_slope_falls_with_lithosphere(rule):
    tab = cf.flux_table(_p(rule))
    assert np.all(np.diff(tab, axis=0) > 0)         # thicker crust: hotter base, more flow
    assert np.all(np.diff(tab, axis=2) > 0)         # steeper surface: more flow
    k = [_kappa(tab, 55, L, .05) for L in (100, 140, 178)]
    assert k[0] > k[1] > k[2]                       # old thick lithosphere keeps the crust cold and stiff
    assert _kappa(tab, 35, 140, .05) < 30           # normal crust over normal lithosphere barely flows


def test_sheet_flows_faster_than_channel():
    a, b = cf.flux_table(_p('channel')), cf.flux_table(_p('sheet'))
    assert np.all(b > a)


def test_persistent_flux_tables_reload_and_track_inputs(tmp_path, monkeypatch):
    monkeypatch.setattr(cf, 'OUTPUTS', tmp_path)
    monkeypatch.setattr(cf, '_TABLES', {})
    monkeypatch.setattr(cf, 'T_AXIS_KM', np.array([40., 50.]))
    monkeypatch.setattr(cf, 'L_AXIS_KM', np.array([120., 180.]))
    monkeypatch.setattr(cf, 'LOGS_AXIS', np.array([-5., -4.]))
    monkeypatch.setattr(cf, 'NPTS', 20)
    build = cf._flux_table
    calls = []

    def count_builds(*args):
        calls.append(args[-2:])
        return build(*args)

    monkeypatch.setattr(cf, '_flux_table', count_builds)
    params = _p('channel')
    cold = cf.flux_table(params)
    files = list(tmp_path.rglob('*.npy'))
    assert len(files) == 1 and calls == [(1, 20)]
    cf._TABLES.clear()
    assert np.array_equal(cf.flux_table(params), cold) and calls == [(1, 20)]

    files[0].write_bytes(b'partial')
    cf._TABLES.clear()
    assert np.array_equal(cf.flux_table(params), cold) and calls == [(1, 20), (1, 20)]
    assert not list(tmp_path.rglob('*.tmp'))

    cf.flux_table(params, 'sheet')
    cf.flux_table({**params, 'rho_crust': params['rho_crust']+1.})
    monkeypatch.setattr(cf, 'T_AXIS_KM', cf.T_AXIS_KM+1.)
    cf.flux_table(params)
    monkeypatch.setattr(cf, 'NPTS', 21)
    cf.flux_table(params)
    monkeypatch.setattr(cf, '_FLUX_TABLE_VERSION', cf._FLUX_TABLE_VERSION+1)
    cf.flux_table(params)
    assert len(list(tmp_path.rglob('*.npy'))) == 6
    assert calls == [(1, 20), (1, 20), (0, 20), (1, 20), (1, 20), (1, 21), (1, 21)]


def test_edge_flow_conserves_volume():
    g = CubeSphere(24)
    rng = np.random.default_rng(1)
    th = 35e3+20e3*rng.random(g.size)
    dom = rng.random(g.size) < .7
    L = 100.+80.*rng.random(g.size)
    p = _p('sheet')
    K, kmax, capped, counted = cf.edge_kappa(th, dom, L, g.nbr, g.dist, g.axis, cf.flux_table(p), cf.T_AXIS_KM,
                                             cf.L_AXIS_KM, cf.LOGS_AXIS, .14, 30., 2e5)
    assert kmax <= 2e5+30. and counted > 0
    h = .9/(kmax*g.diffusion_bound())
    out = cf.diffuse_edges(th, dom, K, h, g.nbr, g.dist, g.axis, g.area)
    assert np.isclose((out*g.area).sum(), (th*g.area).sum(), rtol=1e-12)
    assert np.array_equal(out[~dom], th[~dom])
    assert out.max() <= th.max() and out[dom].min() >= th[dom].min()   # explicit and stable: no new extremes


@pytest.mark.parametrize('rule', ['channel', 'sheet', 'rey'])
def test_plate_layer_flow_keeps_the_crusts_volume(rule):
    g = CubeSphere(48)
    sim = P.PlateSim(g, seed=5, params={'crust_flow_rule': rule, 'threads': 1})
    sim.state()
    for _ in range(3):
        sim.step()
        sim.state()
    w = sim.world
    th = w['thick'].copy()
    th[w['cont']] = th[w['cont']]+np.where(np.arange(w['cont'].sum()) % 7 == 0, 15e3, 0.)   # bumps to spread
    out = cf.flow(sim, th, 1.)
    assert np.isclose((out*g.area).sum(), (th*g.area).sum(), rtol=1e-10)
    assert out[w['cont']].max() < th[w['cont']].max()
    assert sim.erosion_totals['crust_flow_substeps'] >= 1


def test_default_is_rey_and_unknown_rule_raises():
    assert P.PARAMS['crust_flow_rule'] == 'rey'
    sim = P.PlateSim(CubeSphere(16), seed=1, params={'crust_flow_rule': 'nope', 'threads': 1})
    sim.state()
    with pytest.raises(ValueError):
        sim.step()


def test_rey_pins_edges_near_active_convergence_only():
    g = CubeSphere(24)
    rng = np.random.default_rng(2)
    th = 40e3+25e3*rng.random(g.size)
    dom = np.ones(g.size, bool)
    L = np.full(g.size, 140.)
    p = _p('rey')
    fixed, free = cf.flux_table(p, 'channel'), cf.flux_table(p, 'sheet')
    args = (th, dom, L, g.nbr, g.dist, g.axis)
    tail = (cf.T_AXIS_KM, cf.L_AXIS_KM, cf.LOGS_AXIS, .14, 30., 1e30)
    Kf = cf.edge_kappa(*args, fixed, *tail)[0]
    Ks = cf.edge_kappa(*args, free, *tail)[0]
    pin = np.zeros(g.size, bool); pin[:g.size//2] = True
    Kr = cf.edge_kappa(*args, free, *tail, pin, fixed)[0]
    j = np.where(g.nbr >= 0, g.nbr, 0)
    either = pin[:, None] | pin[j]
    ok = g.axis & (g.nbr >= 0)
    assert np.array_equal(Kr[ok & either], Kf[ok & either]) and np.array_equal(Kr[ok & ~either], Ks[ok & ~either])
    assert P.PARAMS['flow_pinned_km'] == 290.


def test_split_step_matches_the_plain_explicit_step():
    g = CubeSphere(48)
    out = {}
    for split in (2e3, 1e30):
        sim = P.PlateSim(g, seed=5, params={'crust_flow_rule': 'sheet', 'threads': 1, 'flow_kappa_split_m2_yr': split})
        sim.state()
        sim.step()
        sim.state()
        w = sim.world
        th = w['thick'].copy()
        th[w['cont']] = th[w['cont']]+np.where(np.arange(w['cont'].sum()) % 5 == 0, 20e3, 0.)
        out[split] = cf.flow(sim, th, 1.)
        assert np.isclose((out[split]*g.area).sum(), (th*g.area).sum(), rtol=1e-10)
    assert np.abs(out[2e3]-out[1e30]).max() < 1e3          # within 1 km of a 20 km bump after 1 Myr


def test_column_slope_matches_dry_airy_derivative():
    from planet_tectonics.deep_crust import bare_mass_gradient, densified_mass
    p = dict(P.PARAMS, flow_slope='column')
    t = cf.T_AXIS_KM*1e3
    delta = .01
    gradient = (densified_mass(t+delta, 0., True, p)-densified_mass(t-delta, 0., True, p))/(2.*delta)
    np.testing.assert_allclose(bare_mass_gradient(t, p), gradient, rtol=1e-7, atol=1e-6)
    ratio = cf._slope_ratio(p)
    np.testing.assert_allclose(ratio, 1.-gradient/(p['rho_mantle']-p['rho_crust']))
    assert (ratio[t <= 35e3] == 1.).all() and 0. < ratio[t == 60e3].item() < 1.
    assert (cf._slope_ratio(dict(p, crust_density_rule='uniform')) == 1.).all()
    with pytest.raises(ValueError, match='flow_slope'):
        cf._slope_ratio(dict(p, flow_slope='other'))
    with pytest.raises(ValueError, match='buoyancy'):
        cf._slope_ratio(dict(p, rho_lower_crust=1500.))


@pytest.mark.parametrize('mode', ['channel', 'sheet'])
def test_column_stress_in_both_tables(mode, monkeypatch, tmp_path):
    monkeypatch.setattr(cf, 'OUTPUTS', tmp_path)
    monkeypatch.setattr(cf, '_TABLES', {})
    monkeypatch.setattr(cf, 'T_AXIS_KM', np.array([35., 60.]))
    monkeypatch.setattr(cf, 'L_AXIS_KM', np.array([140., 180.]))
    monkeypatch.setattr(cf, 'G_AXIS', np.array([.85, 1.]))
    monkeypatch.setattr(cf, 'LOGS_AXIS', np.array([-4., -3.]))
    old = dict(P.PARAMS, flow_slope='uniform')
    p = dict(old, flow_slope='column')
    for table in (cf.flux_table, cf.flux_table_g):
        original = table(old, mode)
        adjusted = table(p, mode)
        np.testing.assert_array_equal(adjusted[0], original[0])
        assert (adjusted[1] < original[1]).all()
        assert (table(dict(p, rho_lower_crust=3000.), mode)[1] > adjusted[1]).all()
        np.testing.assert_array_equal(table(dict(p, crust_density_rule='uniform'), mode), original)
    np.testing.assert_allclose(cf.flux_table_g(p, mode)[:, :, -1], cf.flux_table(p, mode))


def test_root_trace_measures_only_an_isolated_gap_on_the_same_plate(monkeypatch):
    from types import SimpleNamespace
    from scripts.root_trace import RootTrace

    sim = SimpleNamespace(p={'crust_flow_rule': 'rey', 'flow_slope': 'column'}, owner=np.arange(4),
                          world={'cont': np.ones(4, bool)}, g=SimpleNamespace(area=np.full(4, 1e12)),
                          erosion_totals={})

    def replay(s, th, dt):
        assert s.p['flow_slope'] == 'uniform'
        s.erosion_totals['added'] = 1
        return th-2000.

    monkeypatch.setattr(cf, 'flow', replay)
    monkeypatch.setattr(cf, 'pinned_nodes', lambda s: s.pin)
    trace = RootTrace()
    before = np.full(4, 67000.)
    for t, mask in [(-41, [1, 1, 1, 0]), (-40, [0, 0, 0, 0]), (-39, [1, 1, 0, 1])]:
        sim.t, sim.pin = t, np.array(mask, bool)
        if t == -39:
            sim.owner[1] = 20
        trace(sim, before, before-1000., 1.)
    row = trace.rows[0]
    assert len(trace.rows) == 2 and row['gap_loss60'] == pytest.approx(1.)
    assert row['column60'] == pytest.approx(4.) and row['uniform65'] == pytest.approx(8.)
    assert 'gap_loss60' not in trace.rows[1]
    assert not sim.erosion_totals and sim.p['flow_slope'] == 'column'


def test_root_replay_leaves_trajectory_and_ledger_unchanged():
    from scripts.root_trace import RootTrace

    g = CubeSphere(24)
    p = {'crust_flow_rule': 'rey', 'flow_slope': 'column', 'threads': 1}
    a, b = [P.PlateSim(g, seed=7, t0=-3., params=p) for _ in range(2)]
    b._flow_observer = RootTrace()
    for _ in range(3):
        a.step()
        b.step()
        assert a.erosion_totals == b.erosion_totals
        sa, sb = a.state(), b.state()
        assert sa.keys() == sb.keys()
        for key in sa:
            np.testing.assert_array_equal(sa[key], sb[key], err_msg=key)
    assert len(b._flow_observer.rows) == 3


def test_flow_pays_rifting_once_and_recomputes_both_sides(monkeypatch):
    # Node 0 originally subsidizes node 1. Paying the first rift reveals
    # that node 1 cannot fund its own rift and the outflow to node 2.
    sim = P.PlateSim.__new__(P.PlateSim)
    sim.p = _p('rey')
    sim.erosion_totals = {'rift_nodes': 1, 'crust_flow_substeps': 2}
    sim.margin_budget = {}
    area = np.array([2., 1., 4.])
    attempts, accepted = [], []

    def spread(start, dt):
        attempts.append(start.copy())
        sim.erosion_totals['crust_flow_substeps'] += 1
        moved = .5*start[:2]*area[:2]
        return start+np.array([-moved[0], moved[0]-moved[1], moved[1]])/area

    monkeypatch.setattr(sim, '_spread_crust', spread)
    sim._flow_observer = lambda s, a, b, dt: accepted.append((a.copy(), b.copy()))
    before = np.array([100., 100., 10.])
    rift = np.array([-80., -79., 0.])
    flowed, unpaid = sim._funded_flow(before, rift, 1.)
    np.testing.assert_array_equal(attempts, [before, [20, 100, 10], [20, 21, 10]])
    np.testing.assert_array_equal(flowed+unpaid, [10, 30.5, 12.625])
    assert (flowed+unpaid)@area == (before+rift)@area
    np.testing.assert_array_equal(rift, [-80, -79, 0])
    np.testing.assert_array_equal(before, [100, 100, 10])
    assert sim.erosion_totals == {'rift_nodes': 1, 'crust_flow_substeps': 3}
    assert sim.margin_budget == {'flow_overdraw_nodes': 2}
    np.testing.assert_array_equal(accepted, [[before+rift, flowed]])

    for small in [np.zeros(3), np.array([-15., -10., 0.])]:
        attempts.clear()
        flowed, unpaid = sim._funded_flow(before, small, 1.)
        np.testing.assert_array_equal(attempts, [before])
        np.testing.assert_array_equal(flowed, [50, 150, 22.5])
        np.testing.assert_array_equal(unpaid, small)
        assert sim.margin_budget == {'flow_overdraw_nodes': 2}


@pytest.mark.parametrize('excess', [True, False])
def test_flow_cannot_cover_a_negative_column(monkeypatch, excess):
    sim = P.PlateSim.__new__(P.PlateSim)
    sim.p = _p('fitted')
    sim.erosion_totals, sim.margin_budget = {}, {}
    monkeypatch.setattr(sim, '_spread_crust', lambda a, dt: a if excess else -a)
    with pytest.raises(ValueError, match='crust'):
        sim._funded_flow(np.array([10.]), np.array([-11. if excess else 0.]), 1.)
