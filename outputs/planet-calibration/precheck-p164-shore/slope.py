"""Journal 225. Paired one-Myr mountain-belt relaxation with two choices of slope, on unchanged snapshots."""
from types import SimpleNamespace
from unittest.mock import patch
import numpy as np

from planet_grid.paths import OUTPUTS
from planet_grid.sphere_graph import CubeSphere
from planet_tectonics import crust_flow as cf
from planet_tectonics.deep_crust import densified_mass
from planet_tectonics.params import PARAMS, SUBDUCTION
from planet_landscape import graph_landscape as gl


def shifted_table(table, p):
    # Centred difference of the densification integral, 1 m either side, at the table's T knots.
    th = cf.T_AXIS_KM*1e3
    def mass(t):
        return densified_mass(t, np.zeros_like(t), np.ones(t.shape, bool), p)
    slope = 1.-p['rho_crust']/p['rho_mantle']
    effective = slope-(mass(th+1.)-mass(th-1.))/(2*p['rho_mantle'])
    assert (effective > 0).all()
    x = cf.LOGS_AXIS
    result = np.empty_like(table)
    for i, shift in enumerate(np.log10(effective/slope)):
        # Interpolate in log flux as in crust_flow. Continue q ~ slope^3 below the table minimum.
        for j, y in enumerate(table[i]):
            result[i, j] = np.interp(x+shift, x, y)+3*np.minimum(x+shift-x[0], 0.)
    return result


def experiment(sim, data, tables, mode):
    cont = data['continental']
    th = data['crust_thickness_m'].astype(float)
    sim.world = dict(cont=cont, therm=-data['lithosphere_age_myr'].astype(float))
    sim.btype = data['boundary_type']
    sim.conv_rate = data['convergence_mm_yr'].astype(float)/1000.
    sim.belt = np.zeros_like(cont)
    if mode == 'trench':
        p, g = sim.p, sim.g
        reach = (p['subduction_d0_cont_km']+2*p['subduction_sigma_cont_km'])*1000.
        near = gl.distance_to((sim.btype == SUBDUCTION) & (sim.conv_rate > 0), g.nbr, g.dist, reach)
        sim.belt = cont & (near <= reach)
    area = sim.g.area[cont]

    def volume(t):
        return np.array([area @ np.maximum(t[cont]-h, 0.) for h in (60e3, 65e3)])

    before = volume(th)
    after = []
    for table in tables:
        with patch.object(cf, 'flux_table', side_effect=lambda p, mode=None: table[mode or p['crust_flow_rule']]):
            new = cf.flow(sim, th, 1.)
        np.testing.assert_allclose(area @ new[cont], area @ th[cont], rtol=1e-12)
        after.append(volume(new))
    return np.array([before, before-after[0], before-after[1]])/1e15  # million km³


if __name__ == '__main__':
    g = CubeSphere(217)
    arm = OUTPUTS/'planet-calibration'/'sweep-20261207-121816'/'merge_weld-shares_thermal_water_rule-below'
    for mode in ['channel', 'sheet', 'collision', 'trench']:
        rule = 'rey' if mode in ('collision', 'trench') else mode
        p = dict(PARAMS, crust_flow_rule=rule, flow_geotherm='steady', crust_density_rule='pressure')
        sim = SimpleNamespace(g=g, bound=g.diffusion_bound(), t=0., p=p, erosion_totals={})
        tab = {k: cf.flux_table(p, k) for k in ('channel', 'sheet')}
        tables = (tab, {k: shifted_table(t, p) for k, t in tab.items()})
        rows = []
        for seed in range(1001, 1007):
            win = []
            for t in range(-40, 1, 5):
                with np.load(arm/f'seed{seed}/snapshots/t{t:+07.1f}.npz') as data:
                    win.append(experiment(sim, data, tables, mode))
            row = np.mean(win, axis=0)
            rows.append(row)
            print(mode, seed, 'initial, uniform loss, pressure loss at 60 and 65', row.round(5).tolist())
        a, b, c = np.mean(rows, axis=0)
        print(mode, 'mean', a, b, c, 'fraction reduction in loss', 1-c/b)
