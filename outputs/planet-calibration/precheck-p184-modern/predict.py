"""Pass 184. Freeze modern predictions without reading any regional Moho measurements.

From the project root with PYTHONPATH=. run predict.py, columns.py, score.py, maps.py then matched.py here.
Reuses cached n217 references. This is a static inversion, never advance these plates.
"""
import json

import numpy as np

from planet_earth.reference import ice_mask
from planet_grid.fields import equirect_nodes
from planet_grid.paths import OUTPUTS
from planet_grid.sphere_graph import CubeSphere
from planet_reviews.atlas_terrain import reduce_grid
from planet_tectonics import mantle_flow as mf
from planet_tectonics.isostasy import _solid_thickness
from planet_tectonics.mantle import measured_power_air_m2
from scripts.earth_relief import infer, infer_aligned
from scripts.historical_start import HistoricalSim

REF = OUTPUTS/'planet-reference'
OUT = OUTPUTS/'earth-modern-184'


def rms(g, x, mask):
    return float(np.sqrt(np.average(x[mask]**2, weights=g.area[mask])))


def setup(g):
    z = np.load(REF/'earth-n217.npz')['elevation_m'].astype(float)
    age = np.load(REF/'earth-seafloor-age-n217.npz')
    ocean = (age['dated_share'] > .5) & np.isfinite(age['age_myr'])
    arrays = dict(owner=(g.xyz[:, 1] < 0.).astype(int), ages=np.where(ocean, age['age_myr'].astype(float), np.nan),
                  velocity=np.array([[1., 0., 0.], [-1., 0., 0.]]))
    sim = HistoricalSim(g, arrays, 0)
    p = sim.p
    assert np.array_equal(sim.world['cont'], ~ocean)
    assert p['sediment_compaction'] and p['continental_sediment'] and p['mantle_water_rule'] == 'lagged'
    gs = np.load(REF/'globsed-n217.npz')
    h = gs['sediment_m'].astype(float)
    measured = ocean & (gs['valid_share'] > .5) & np.isfinite(h)
    # Only world columns are read by the static surface solve. The plate rasters stay untouched.
    sim.world['sed'][measured] = _solid_thickness(h[measured], p['phi0_ocean'], p['compaction_c_ocean_per_km'])
    return sim, z, measured & (z < 0)


def settled(sim, thick):
    initial = sim.sea_level
    try:
        for _ in range(50):
            z, bulk, sea = sim.surface(thick)
            if abs(sim.sea_level-sea) < .001:
                return z, bulk, sea
            sim.sea_level = sea
        raise RuntimeError('Water loads did not settle')
    finally:
        sim.sea_level = initial


def ocean_field(sim, z, mask):
    """Projected least squares. Fit an intercept on ocean only, never apply one to the planet."""
    g, p = sim.g, sim.p
    assert not sim.dyn.any()
    bare = settled(sim, None)[0]
    air = (z[mask]-bare[mask])*(1-p['rho_water']/p['rho_mantle'])
    # measured_power is a sum of squared orthonormal coefficients. mf.spectrum
    # returns mean square over the sphere, smaller by its solid angle.
    power = measured_power_air_m2()/(4*np.pi)
    L = len(power)-1
    degree = mf.alm_l(L)
    xyz = g.xyz[mask]
    da = 4*np.pi*g.area[mask]/g.area.sum()
    alm = np.zeros(len(degree), dtype=complex)
    error = []
    # Under full-sphere quadrature the normal matrix is identity. Masking and
    # centring only reduce its eigenvalues. Use a unit step then project each degree.
    for i in range(101):
        r = air-mf.synthesis(alm, L, xyz, nthreads=2)
        r -= np.average(r, weights=da)
        error.append(float(np.sqrt(np.average(r*r, weights=da))))
        if i == 100:
            break
        alm += mf.point_alm(xyz, r*da, L)
        alm *= np.minimum(1., np.sqrt(power/np.maximum(mf.spectrum(alm, L), 1e-30)))[degree]
    assert np.all(np.diff(error) <= 1e-6) and np.all(mf.spectrum(alm, L) <= power+1e-6)
    field = mf.synthesis(alm, L, g.xyz, nthreads=2)
    rotated = mf.synthesis(alm*(-1.)**mf.alm_m(L), L, g.xyz, nthreads=2)
    for f in (field, rotated):
        assert np.sqrt(np.average(f**2, weights=g.area)) < 406.  # measured air RMS ~405.4 m
    return field, rotated, dict(ocean_air_rms_m=error, global_support_rms_m=float(np.sqrt(mf.spectrum(alm, L).sum())),
                                ocean_fraction=float(da.sum()/(4*np.pi)))


def main():
    OUT.mkdir(exist_ok=True)
    g = CubeSphere(217)
    sim, z, ocean = setup(g)
    c = sim.world['cont']
    land = c & (z > 0) & ~ice_mask(g)
    prior = sim.world['thick'].copy()
    original = sim.dyn.copy()
    # Vary the truth relative to the initial guess, including thinned and thickened material.
    truth = prior.copy()
    truth[c] += 3000*np.sin(6*g.xyz[c, 0])
    synthetic = settled(sim, truth)[0]
    recovered, _ = infer_aligned(sim, synthetic)
    err = rms(g, recovered-truth, land)
    print('Synthetic crystalline RMS (m)', err, flush=True)
    assert err < 100.
    sim.dyn = np.zeros_like(original)
    field, rotated, info = ocean_field(sim, z, ocean)
    info['synthetic_m'] = err
    print('Ocean air RMS (m)', info['ocean_air_rms_m'][::25], flush=True)
    reference = reduce_grid(z[equirect_nodes(g, 720)], 4)
    predictions = dict(z=z, land=land, support=field, random_support=original, rotated_support=rotated)
    for name, dyn in [('prior', original), ('rank', original), ('random', original),
                      ('zero', np.zeros(g.size)), ('ocean', field), ('rotated', rotated)]:
        # As in HistoricalSim's initial solve all supplied fields are air-loaded.
        sim.dyn = dyn
        if name == 'prior':
            thick, fit = prior, {}
        elif name == 'rank':
            thick, fit = infer(sim, reference, spatial=True)
        else:
            thick, fit = infer_aligned(sim, z)
        elev, bulk, level = settled(sim, thick)
        water = np.maximum(-elev, 0.)@g.area/1e9
        assert abs(water/1.335e9-1) < 1e-6
        fit.update(land_rms_m=rms(g, elev-z, land), level_m=level, water_km3=float(water),
                   support_rms_m=rms(g, dyn, land))
        print(name, fit, flush=True)
        info[name] = fit
        predictions[name] = (thick+bulk)/1000
        predictions[name+'_elevation'] = elev
    np.savez_compressed(OUT/'predictions.npz', **predictions)
    (OUT/'fit.json').write_text(json.dumps(info, indent=2, allow_nan=False), encoding='utf8')


if __name__ == '__main__':
    main()
