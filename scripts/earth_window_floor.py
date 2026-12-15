"""Submergence of land, independent of spill height or ocean connectivity."""
import copy

import numpy as np

from planet_tectonics.lithosphere import elevation_term, submerged_increment
from scripts.earth_event_atlas import largest, low, save
from scripts.earth_window_read import Regions, field_terms


def metrics(z, a, ref):
    """z and ref in m, a in Mkm². A metre over a million km² is 1,000 km³."""
    rank = np.argsort(z)
    weights = a/a.sum()
    median = rank[np.searchsorted(np.cumsum(weights[rank]), .5)]
    depth = np.maximum(-z, 0.)
    return dict(area=a.sum(), z=weights@z, ref=weights@ref, median=z[median],
                deficit=weights@depth, km3=1e3*(a@depth), wet=a[z <= 0].sum(),
                below200=a[z < -200].sum(), below500=a[z < -500].sum(),
                below1000=a[z < -1000].sum(), low=a[low(z)].sum(),
                high=a[z > 500].sum(), mae=weights@np.abs(z-ref))


def local_metrics(reg, t, z, *, fixed=False, patch=False):
    """z contains one value per reference column, sampled at the control locations."""
    eligible = reg.paths['key'][250 if fixed else t] >= 0
    for region, mask in reg.masks.items():
        use = eligible & mask
        if not use.any():
            continue
        result = metrics(z[use], reg.a[use], reg.ref[use])
        if patch:
            own = np.zeros(reg.g.size, bool)
            own[reg.paths['modern'][use & low(z)]] = True
            result['patch'] = largest(reg.g, reg.g.area/1e12, own) if own.any() else 0.
        yield region, use, result


class Depth:
    """Callable observer for earth_window_branch.simulate, readings on identical paths."""
    def __init__(self, until=0, fixed=False):
        self.rows = []
        self.reg = None
        self.until = until
        self.fixed = fixed

    def __call__(self, sim, hosts, st, result, out):
        t = int(-sim.t)
        if self.reg is None:
            self.reg = Regions(sim.g)
        z = sim._surface[1][self.reg.paths['world'][t]]
        for region, _, row in local_metrics(self.reg, t, z, fixed=self.fixed):
            self.rows.append(dict(age=t, region=region, sea=sim.sea_level, **row))
        if t == self.until:
            save(out/'depth.csv', self.rows)


def dry_budget(sim, st):
    """Invert the applied thermal and mantle terms, including the actual wet multiplier.

    Dry-equivalent elevation G(h) = h - min(h, 0)*rho_water/rho_mantle, with h
    relative to the loading sea. The flag error is the discrepancy between the
    effective dry mantle increment and its nominal air value, including swells.
    These six terms add to the committed elevation (relative to the solved sea).
    """
    f = field_terms(sim, st)
    p = sim.p
    load = sim.loading_sea_level
    rw = p['rho_water']/p['rho_mantle']

    def dry(h):
        return h - rw*np.minimum(h, 0.)

    h = f['bed']-load
    after = h-f['thermal']
    before = after-f['dynamic']
    thermal = np.where(f['cont'], elevation_term(sim.t-sim.world['therm'], p), 0.)
    air = f['placed']+f['random']+f['swell']
    columns = dry(before)+load
    flag = dry(h)-dry(before)-thermal-air
    wet = h-dry(h)
    if not sim._continuous_mantle():
        np.testing.assert_allclose(dry(after)+thermal, dry(h), atol=1.e-7)
    else:
        np.testing.assert_allclose(flag, 0., atol=1.e-7)
    np.testing.assert_allclose(columns+thermal+air+flag+wet-sim.sea_level, f['z'], atol=1.e-7)
    return dict(column=columns, cooling=thermal, air=air, flag=flag, immersed=wet,
                rest=f['random'], placed=f['placed'], swell=f['swell'], solid=f['solid'],
                crust=f['crust'], bulk=f['bulk'], cont=f['cont'], z=f['z'])


def surface_cases(sim, budget):
    """Separate wet amplification from the actual draw. Keep the previous loading sea."""
    f = copy.copy(sim)
    f.sea_level = sim.loading_sea_level
    f.p = sim.p.copy()
    air = budget['air']
    rest = budget['rest']
    k = f.p['rho_mantle']/(f.p['rho_mantle']-f.p['rho_water'])
    factor = np.where(np.abs(sim.dyn-air) < 1.e-8, 1., k)
    if not sim._continuous_mantle():
        np.testing.assert_allclose(sim.dyn, (air-budget['swell'])*factor+budget['swell'], atol=1.e-6)
    for name in ('actual', 'no_unplaced', 'no_mantle', 'continuous', 'continuous_placed'):
        if name == 'actual':
            f.dyn = sim.dyn
        elif name == 'no_unplaced':
            f.dyn = sim.dyn-factor*rest
        elif name == 'no_mantle':
            f.dyn = np.zeros_like(sim.dyn)
        else:
            f.p['mantle_water_rule'] = 'continuous'
            f.dyn = air if name == 'continuous' else air-rest
        z, _, sea = f.surface()
        if name == 'actual':
            np.testing.assert_array_equal(z, sim._surface[1])
        if name == 'continuous':
            # Same column before applying external terms. Both continuous
            # increments act additively in dry space.
            base = budget['column']-f.sea_level
            expected = submerged_increment(np.zeros_like(base), base+budget['cooling']+air, f.p)
            np.testing.assert_allclose(z+sea-f.sea_level, expected, atol=1.e-7)
        np.testing.assert_allclose(f.g.area@np.maximum(-z, 0.)/1e9, f.p['water_volume_km3'], rtol=1.e-7)
        yield name, z, sea
