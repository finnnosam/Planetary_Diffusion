"""Mantle-frame slab flow and hotspots.

Plates drift over the mantle. The slab record supplies the pattern of
dynamic topography. An empty record supplies no support. With measured
power and earth_corr, each degree carries only the share attributed to
slabs on Earth. Plumes add local swells and volcanic crust separately.
"""
import numpy as np

from planet_tectonics.mantle_flow import MantleFlow

# Earth's residual topography, expected power per degree l = 1 .. 30 (km^2; orthonormal real harmonics, sum over m;
# water-loaded with Delta rho 2,300 kg/m^3): Valentine & Davies (2020), G-cubed 21, e2020GC009240, the posterior of their
# Gaussian-process model of the high-accuracy oceanic spot data of Hoggard et al. (2017), from the coefficients they
# publish (github.com/valentineap/DynamicTopographyGP, paper_supplementary_data/sph_coeff_high_accuracy_spot.dat, md5
# f27d803b3fb627606525fd96f1fd1e0f): sum over m of (mean^2 + posterior variance). Mean square sum / 4 pi: rms 0.58 km
# water-loaded, 0.41 km air-loaded; 0.29 of the power at l 1-3, 0.39 at 4-8, 0.33 at 9-30; P30 / P2 0.035. (The
# paper's "~85% in degrees 1-3" is the share of degrees 1-15: its script sums the first 15 per-degree powers; journal 80.)
VD2020_POWER_KM2 = (0.2091, 0.6188, 0.3940, 0.3111, 0.4783, 0.2652, 0.3287, 0.2576, 0.1478, 0.1486,
                    0.1389, 0.1106, 0.0881, 0.0866, 0.0725, 0.0653, 0.0615, 0.0543, 0.0501, 0.0488,
                    0.0427, 0.0408, 0.0382, 0.0343, 0.0321, 0.0289, 0.0275, 0.0257, 0.0245, 0.0218)
VD2020_LOAD_KG_M3 = (2300., 3300.)      # the measurement's water-load and air-load density contrasts (Hoggard et al.)

# Degree correlation r_l, l = 1 .. 30, of Earth's measured residual topography (VD2020's posterior-mean coefficients,
# data/mantle/vd2020_sph_coeff_high_accuracy_spot.dat, md5 f27d803b3fb627606525fd96f1fd1e0f) with E3: Earth's own
# subduction history (Muller et al. 2019, Tectonics 38, 1884-1907) through D's unchanged SlabRecord and kernels
# (journal 70; present-day load layers of precheck-p50-geoid/e3_loads.npz with slab_alpha 'thermo', rms 645 m).
# Pass 101 (journal 136; outputs/planet-calibration/precheck-p101-degree/earth_degree_corr.py): the file's real
# harmonics read as cosine on m < 0, sine on m > 0, with the Condon-Shortley phase, the only reading that agrees with
# Holdt et al. (2022)'s independent degree 1-30 grid on the oceanic nodes (r 0.64 against <= 0.22 for every other).
# Bands: l 1-3 +0.77, 4-10 +0.07, 11-30 +0.00 (the tomographic slab proxy E1: +0.76 / +0.21 / +0.09).
EARTH_SLAB_CORR = (+0.997, +0.882, +0.322, -0.012, +0.314, +0.006, +0.030, +0.151, -0.067, +0.401,
                   -0.076, -0.107, +0.194, +0.247, +0.020, -0.045, -0.042, -0.053, +0.070, +0.175,
                   -0.101, +0.080, -0.110, -0.131, -0.076, +0.179, -0.094, -0.084, +0.028, -0.077)


def placed_share(lmax):
    """flow_placed 'earth_corr': the share of each degree's measured power the slab flow carries, max(r_l, 0)^2 from
    EARTH_SLAB_CORR (index = degree; [0] = 0; degrees beyond 30, which the measurement does not reach, 0)."""
    out = np.zeros(lmax+1)
    r = np.clip(np.asarray(EARTH_SLAB_CORR), 0., None)**2
    n = min(r.size, lmax)
    out[1:n+1] = r[:n]
    return out


def measured_power_air_m2():
    """VD2020_POWER_KM2 as an air-loaded power array indexed by degree (m^2; [0] = 0)."""
    w, a = VD2020_LOAD_KG_M3
    return np.concatenate(([0.], np.asarray(VD2020_POWER_KM2)*1e6*(w/a)**2))


PARAMS = {
    'hotspots_initial': 10, 'hotspot_birth_per_myr': .05,
    'hotspot_life_myr': (60., 180.),
    'hotspot_flux_km3_myr': (2000., 15000.),      # steady volcanic output (Hawaii ~1e6 km3 over ~70 Myr)
    'hotspot_radius_km': 60., 'hotspot_swell_m': 800., 'hotspot_swell_radius_km': 500.,
    'lip_volume_km3': (5e5, 4e6), 'lip_radius_km': 600., 'lip_duration_myr': 2.,
    'rho_mantle': 3300., 'rho_water': 1030., 'threads': None,
    'slab_dip_deg': 58., 'lm_sink_mm_yr': 12., 'flow_z_cut_km': 300., 'flow_lmax': 31, 'viscosity_file': None,
    'slab_alpha': 'thermo', 'flow_power': 'flow', 'flow_placed': 'all', 'mantle_interface': 'open',
    'slab_transport': 'kinematic',
}


def check_mantle_params(params):
    retired = {'dyn_rule', 'dyn_std_m', 'dyn_lmax', 'dyn_slope', 'dt_knot_myr', 'residual_time'} & params.keys()
    if retired:
        raise ValueError(f"Retired mantle parameters {sorted(retired)}. Use the original revision for old runs.")


class Mantle:
    def __init__(self, graph, rng, t0, params=None):
        self.g, self.rng = graph, rng
        self.p = p = {**PARAMS, **(params or {})}
        check_mantle_params(p)
        self.t0 = float(t0)
        if p['flow_placed'] not in ('all', 'earth_corr'):
            raise ValueError(f"flow_placed {p['flow_placed']!r}: 'all' or 'earth_corr'")
        self.flow = MantleFlow(graph, p)
        self.hotspots = []
        for _ in range(p['hotspots_initial']):
            self._new_hotspot(t0, lip=False, age=rng.uniform(0, p['hotspot_life_myr'][0]))

    def _new_hotspot(self, t, lip=True, age=0.):
        p, rng = self.p, self.rng
        v = rng.normal(size=3); v /= np.linalg.norm(v)
        life = rng.uniform(*p['hotspot_life_myr'])
        self.hotspots.append({'pos': v, 'start': t-age, 'end': t-age+life,
                              'flux_m3_yr': np.exp(rng.uniform(*np.log(p['hotspot_flux_km3_myr'])))*1e9/1e6,
                              'lip_m3': np.exp(rng.uniform(*np.log(p['lip_volume_km3'])))*1e9 if lip else 0.})

    def advance(self, t, dt):
        """Births and deaths of plumes over (t - dt, t]."""
        p = self.p
        for _ in range(self.rng.poisson(p['hotspot_birth_per_myr']*dt)):
            self._new_hotspot(t)
        self.hotspots = [h for h in self.hotspots if h['end'] > t]
        live = {h['pos'].tobytes() for h in self.hotspots}
        self._discs = {k: v for k, v in self.__dict__.get('_discs', {}).items() if k[0] in live}

    def _disc(self, pos, radius_m):
        """Gaussian disc of radius_m about the fixed mantle-frame point pos: a pure function of both, kept per live
        hotspot (journal 154: computed several times a step, the same each time); the array is read-only."""
        cache = self.__dict__.setdefault('_discs', {})
        key = (pos.tobytes(), float(radius_m))
        w = cache.get(key)
        if w is None:
            ang = np.arccos(np.clip(self.g.xyz@pos, -1, 1))*self.g.radius
            w = np.exp(-.5*(ang/radius_m)**2)
            w.flags.writeable = False
            cache[key] = w
        return w

    def subduct(self, t, dt, xyz, dirn, mass_kg, speed_m_yr):
        """Move the record over (t - dt, t], add this step's parcels (at the trench, z = 0), merge
        the lower mantle and solve the flow."""
        rec = self.flow.record
        self.flow.advance_record(dt)
        rec.deposit(xyz, dirn, mass_kg, speed_m_yr, t)
        rec.merge(self.g, self.flow.z_cut)
        self.flow.update()

    def swells(self, t):
        out = np.zeros(self.g.size)
        for h in self.hotspots:
            if h['start'] <= t < h['end']:
                out = out+self.p['hotspot_swell_m']*self._disc(h['pos'], self.p['hotspot_swell_radius_km']*1e3)
        return out

    def topography(self, t, wet=None):
        """Water-load the slab field under the sea and add local plume swells."""
        p = self.p
        fw = 1. if wet is None else np.where(wet, p['rho_mantle']/(p['rho_mantle']-p['rho_water']), 1.)
        return self.flow.h_air*fw+self.swells(t)

    def volcanic(self, t, dt):
        """Volcanic crust added over (t - dt, t] (m of crust per node): steady plume output and LIP bursts."""
        p, a = self.p, self.g.area
        out = np.zeros(self.g.size)
        for h in self.hotspots:
            if not (h['start'] < t and h['end'] > t-dt):
                continue
            w = self._disc(h['pos'], p['hotspot_radius_km']*1e3)
            out += h['flux_m3_yr']*dt*1e6*w/(w*a).sum()
            if h['lip_m3'] > 0 and t-dt < h['start']+p['lip_duration_myr']:
                wl = self._disc(h['pos'], p['lip_radius_km']*1e3)
                out += h['lip_m3']*min(dt, p['lip_duration_myr'])/p['lip_duration_myr']*wl/(wl*a).sum()
        return out
