"""Historical initial conditions for the plate-origin experiment.

The Müller age grid and topologies use the same 250 Ma frame. Treat the
non-ocean mask as continental unless testing coastline reconciliation.
Retain Earth-derived *distributions* for
unobserved crust, sediment and thermal state. No later map is assimilated.
"""
from pathlib import Path

import numpy as np

from planet_grid import fields
from planet_grid.paths import DATA
from planet_grid.sphere_graph import CubeSphere
from planet_landscape import graph_landscape as gl
from planet_tectonics.crust_kernels import quantile_map
from planet_tectonics.graphops import fill_label_gaps, nearest_label
from planet_tectonics.isostasy import loose_cap
from planet_tectonics.lithosphere import elevation_term, start_ages_crust
from planet_tectonics.params import EARTH_STABLE_CRUST_KM
from planet_tectonics.plates import PlateSim
from planet_tectonics.start import start_sediment

SEED = 17001


def reconstruction():
    import pygplates as pg

    root = DATA/'Muller2019'
    name = 'Muller_etal_2019_PlateMotionModel_v2.0_Tectonics_Updated'
    src = root/name/name/'SimplifiedFiles'
    rot = pg.RotationModel(str(src/'Muller_etal_2019_CombinedRotations.rot'))
    topo = pg.FeatureCollection(str(src/'Muller_etal_2019_PlateBoundaries_DeformingNetworks.gpmlz'))
    return rot, topo


def prepare(path, n=217, *, coast_reference=None, coast_method='full'):
    """Rasterize once. Retain plate IDs, stage vectors and source coverage."""
    if coast_method not in ('full', 'motion', 'attached'):
        raise ValueError(f'Unknown coastline method {coast_method!r}')
    if coast_method != 'full' and coast_reference is None:
        raise ValueError('The collision check needs the starting relief')
    import h5py
    import pygplates as pg

    g = CubeSphere(n)
    root = DATA/'Muller2019'
    rot, topo = reconstruction()
    resolved = []
    pg.resolve_topologies(topo, rot, resolved, 250.)
    rigid = [r for r in resolved if isinstance(r, pg.ResolvedTopologicalBoundary)]
    part = pg.PlatePartitioner(rigid, rot, pg.SortPartitioningPlates.by_partition_type_then_plate_area)
    labels = np.full(g.size, -1, np.int64)
    for i, x in enumerate(g.xyz):
        feature = part.partition_point(pg.PointOnSphere(*x))
        if feature is not None:
            labels[i] = feature.get_feature().get_reconstruction_plate_id()
    coverage = g.area[labels >= 0].sum()/g.area.sum()
    if coverage < .95:
        raise ValueError(f'Incomplete reconstruction ({coverage:.2%})')
    if (labels < 0).any():
        labels, _ = nearest_label(labels, g.nbr, g.dist)
    ids, plate = np.unique(labels, return_inverse=True)
    velocities = []
    for k in ids:
        stage = rot.get_rotation(249., int(k), 250., use_identity_for_missing_plate_ids=False)
        if stage is None:
            raise ValueError(f'Missing rotation for plate {k}')
        pole, angle = stage.get_euler_pole_and_angle()
        velocities.append(np.array(pole.to_xyz())*angle*g.radius/1e4)  # rad/Myr to cm/yr
        # Check sign and convention against the library on a few vectors.
        m = fields.rotation(np.array(pole.to_xyz()), angle)
        for x in np.eye(3):
            np.testing.assert_allclose(m@x, (stage*pg.PointOnSphere(*x)).to_xyz(), atol=1e-9)
    grid = 'Muller_etal_2019_Tectonics_v2.0_netCDF'
    with h5py.File(root/grid/grid/f'Muller_etal_2019_Tectonics_v2.0_AgeGrid-250.nc') as f:
        def index(axis, coord):
            a = f[axis][:]
            return np.rint((coord-a[0])/(a[1]-a[0])).astype(int)
        lat = np.degrees(np.arcsin(g.xyz[:, 2]))
        lon = np.degrees(np.arctan2(g.xyz[:, 1], g.xyz[:, 0]))
        age = f['z'][:][index('lat', lat), index('lon', lon)].astype(float)
    if np.any((age < 0.) | (age > 1000.)):
        raise ValueError('Unexpected ocean ages')
    coast_fit = None
    if coast_reference is not None:
        from scripts.earth_relief import collision_risk, detached_additions, reconcile_coasts, sample
        risk = None
        if coast_method != 'full':
            c = np.isnan(age)
            z = sample(coast_reference, g.xyz)
            risk = collision_risk(g, plate, velocities, c, z)
            if coast_method == 'attached':
                detached = detached_additions(g, plate, c, z, risk)
                risk |= detached
        age, coast_fit = reconcile_coasts(g, age, coast_reference, protect=risk)
        if risk is not None:
            coast_fit.update(method=coast_method, protected_km2=g.area[risk].sum()/1e6)
            if coast_method == 'attached':
                coast_fit['detached_km2'] = g.area[detached].sum()/1e6
        print('Experimental change to the Müller crust mask', coast_fit)
    with path.open('xb') as f:
        np.savez_compressed(f, n=n, ids=ids, owner=plate, velocity=velocities, ages=age, coverage=coverage)
    print('Plate IDs', ids, 'coverage', coverage, 'continental area', g.area[np.isnan(age)].sum()/g.area.sum())
    return coast_fit


def perturb(v, member):
    """Three opposite pairs of 1% vector perturbations. Never touch the simulation RNG."""
    if member not in range(7):
        raise ValueError('Expected historical member 0 to 6')
    if member == 0:
        return v.copy()
    rng = np.random.default_rng([SEED, 170, (member-1)//2])
    delta = rng.normal(size=v.shape)
    norm = lambda x: np.linalg.norm(x, axis=1, keepdims=True)
    return v+(.01 if member % 2 else -.01)*norm(v)*delta/norm(delta)


class HistoricalSim(PlateSim):
    """Substitute the initial rasters and stage poles only. Evolution is inherited."""

    def __init__(self, g, arrays, member, changes=None):
        self.initial = arrays
        self.member = member
        # The existing "random" branch preserves the supplied Euler vectors
        # instead of overwriting them with the initial ocean force estimate.
        super().__init__(g, seed=SEED, params={**(changes or {}), 'threads': 2, 'start_poles': 'random'})
        del self.initial
        if not np.array_equal(self.owner, arrays['owner']):
            raise ValueError('Initial composition changed plate labels')

    def _init_supercontinent(self, *_):
        g, p, rng = self.g, self.p, self.rng
        cover_support = self.dyn
        if 'slabs' in self.initial:
            from scripts.earth_mantle import inherit
            reference = inherit(self.mantle, self.initial['slabs'])
            # Paired responses share the reference sediment ranks as well as the inferred crust.
            cover_support = reference+self.mantle.swells(self.t)
            self.dyn = self.mantle.topography(self.t)
        owner, age = self.initial['owner'], self.initial['ages']
        c = np.isnan(age)
        # Like the standard start, use correlated ranks for stable continental
        # thickness, thermal age and sediment and taper the margin over 200 km.
        coast = gl.distance_to(~c, g.nbr, g.dist)
        rank = fields.random_field(g.xyz, 24, 2., rng)
        stable = quantile_map(rank[c], g.area[c], target=tuple(1000*k for k in EARTH_STABLE_CRUST_KM))
        thick = np.full(g.size, p['ocean_thick_m'], dtype=float)
        thick[c] = stable-(p['cont_ref_thick_m']-28000.)*np.clip(1-coast[c]/200e3, 0., 1.)
        field = fields.random_field(g.xyz, 8, 2., rng)[c]
        quantiles = (np.argsort(np.argsort(field))+.5)/len(field)
        born = self.t-age
        born[c] = self.t-(1500.+2000.*quantiles)
        thermal = start_ages_crust(coast[c], thick[c], g.area[c], quantiles)
        bare = (p['cont_ref_elev_m']+(stable-p['cont_ref_thick_m'])*(1.-p['rho_crust']/p['rho_mantle'])
                +cover_support[c]+elevation_term(thermal, p))
        sediment = p['pelagic_m_myr']*age
        sediment[c] = start_sediment(stable, g.area[c], g.xyz, c, np.random.default_rng([self.seed, 9]), p,
                                     bare=bare)
        rock = np.where(c, sediment, np.maximum(sediment-loose_cap(c, p), 0.))
        for k, v in enumerate(perturb(self.initial['velocity'], self.member)):
            speed = np.linalg.norm(v)
            pl = self._new_plate(v if speed else [0., 0., 1.], speed)
            pl.mask[:] = owner == k
            pl.cont[:] = pl.mask & c
            pl.thick[:] = thick
            pl.born[:] = born
            pl.therm[c] = self.t-thermal
            pl.sed[:] = sediment
            pl.rock[:] = rock

    def _start_poles_from_forces(self):
        raise RuntimeError('Initial poles come from the reconstruction')


def advect_domains(g, departure, rotations, material, aliases):
    """Backtrace the material winner and the local departure plate through their own rotations.

    At overlap prefer the actual winner if its motion reaches here. At a gap
    extend neighbouring valid domains, just as ridge cells acquire a host.
    The departure grid uses internal IDs. A secondary raster can share a host.
    """
    moving = np.array([aliases.get(i, i) for i in range(int(material.max())+1)])[material]
    domain = np.full(g.size, -1, np.int64)
    for pid, rot in rotations.items():
        # Check the union once. An admissible material winner beats a local fallback.
        i = np.flatnonzero((moving == pid) | (departure == pid))
        if not len(i):
            continue
        src = fields.nearest_nodes(g, g.xyz[i]@rot)
        ok = (departure[src] == pid) & ((moving[i] == pid) | (domain[i] < 0))
        domain[i[ok]] = pid
    if not (domain >= 0).any():
        raise ValueError('No live departure domains reached the grid')
    return fill_label_gaps(domain, g.nbr, g.dist)[0]


class Driven(HistoricalSim):
    """Replace event choices and velocity updates. The plate physics steps normally."""

    def _world_from(self, idx, claimed, record=True):
        super()._world_from(idx, claimed, record)
        if hasattr(self, '_departure_domains'):
            # owner_slot keeps addressing the exact raster for all reads and writes.
            self.material_owner = self.owner
            departure, rotations, aliases = self._departure_domains
            self.owner = advect_domains(self.g, departure, rotations, self.material_owner, aliases)
            del self._departure_domains

    def _classify(self):
        if hasattr(self, 'material_owner'):
            # A grid that lost its last cell during consumption cannot host a contact.
            live = [pl.id for pl in self.plates]
            dead = ~np.isin(self.owner, live)
            if dead.any():
                self.owner = fill_label_gaps(np.where(dead, -1, self.owner), self.g.nbr, self.g.dist)[0]
        super()._classify()
        if hasattr(self, '_contacts'):
            self._contacts.orient(self)

    def state(self):
        state = super().state()
        if hasattr(self, 'material_owner'):
            state['material_plate_id'] = self.material_owner.astype(np.int32)
        return state

    def _update_motion(self):
        pass

    def _merge_events(self):
        pass

    def _split_events(self):
        pass

    def _separate_pieces(self):
        pass


def historical(path, member, changes=None, *, sim_class=HistoricalSim, slabs=None):
    with np.load(path, allow_pickle=False) as data:
        arrays = dict(data)
    if slabs is not None:
        arrays['slabs'] = slabs
    sim = sim_class(CubeSphere(int(arrays['n'])), arrays, member, changes)
    return sim, dict(initial_ids=arrays['ids'].tolist(), coverage=float(arrays['coverage']),
                     rng_seed=SEED, perturbation=member, inherited_slabs=slabs is not None)


if __name__ == '__main__':
    import sys
    prepare(Path(sys.argv[1]))
