"""Check the displaced-water predictor and corrector against iterated water balance. Journal 225."""
from unittest.mock import patch
import numpy as np

from planet_grid.paths import OUTPUTS
from planet_grid.sphere_graph import CubeSphere
from planet_tectonics import surface
from planet_tectonics.sim import PlateSim
from relax import read


def residual(sim):
    solve = surface.displaced_surface
    result = {}

    def instrument(base, height, mass, rm, rw, dry, wet):
        with patch.object(wet, 'deflection', return_value=0.):
            first = solve(base, height, mass, rm, rw, dry, wet)
        corrected = solve(base, height, mass, rm, rw, dry, wet)
        z = corrected
        for _ in range(10):
            prev = z
            load = mass+rw*(np.minimum(base, 0.)-np.minimum(z, 0.))
            z = base+height-dry.deflection(load)
        for name, estimate in [('first', first), ('corrected', corrected), ('last change', prev)]:
            delta = np.abs(estimate-z)
            result[name] = np.sqrt(np.average(delta**2, weights=sim.g.area)), np.percentile(delta, 99), delta.max()
        return corrected

    with patch.object(surface, 'displaced_surface', instrument):
        sim.elevation()
    return result


if __name__ == '__main__':
    arm = OUTPUTS/'planet-calibration'/'sweep-20261207-121816'/'merge_weld-shares_thermal_water_rule-below'
    sim = PlateSim(CubeSphere(217), seed=1001, params={'threads': 2, 'water_load_rule': 'displaced'})
    print('Each triple in m: area RMS, node p99, maximum')
    for seed in range(1001, 1007):
        with np.load(arm/f'seed{seed}/snapshots/t+0000.0.npz') as data:
            read(sim, data)
        print(seed, {k: np.round(v, 4).tolist() for k, v in residual(sim).items()})

    p = sim.p
    p.update(sediment_compaction=False, lithosphere='none', water_volume_km3=None, crust_density_rule='uniform')
    sim.dyn[:] = 0.
    sim.sea_level = 0.
    i = np.flatnonzero(sim.world['cont'])[0]
    sim.world['thick'][i] = p['cont_ref_thick_m']-7000.
    fill = (7000.*(p['rho_mantle']-p['rho_crust'])-p['cont_ref_elev_m']*p['rho_mantle'])/(
        p['rho_mantle']-p['rho_sediment'])
    for rule in ['column', 'displaced']:
        p['water_load_rule'] = rule
        levels = []
        for s in (fill-.001, fill+.001):
            sim.world['sed'][i] = s
            levels.append(sim.elevation()[i])
        print(rule, 'surface change for 2 mm extra fill (m)', levels[1]-levels[0])
