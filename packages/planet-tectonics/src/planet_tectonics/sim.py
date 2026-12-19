"""Plate layer, part 1 (docs/planet-layer-plan.md, step 5): rigid plates on the cube sphere, each keeping its crust in
its own rotating frame; ridges, subduction, collision thickening and ocean-floor ages; a supercontinent start.

Representation
--------------
Every plate owns a full raster on the same CubeSphere node set, interpreted in the plate's own frame, plus a
rotation Q (plate frame -> world). Each step (default 1 Myr):

1. rotate every plate about its Euler pole;
2. world node p is *claimed* by plate k if k's raster is set at the node nearest Q_k^T p;
3. no claim = divergence: new oceanic crust (7 km, age 0) joins the nearest plate (ridge);
   several claims = convergence: continental crust beats oceanic, younger ocean beats older; the losing ocean is
   subducted; losing continental crust under continental crust is added to the winner's thickness (collision);
4. thick crust spreads laterally (diffusion of thickness within continents: gravitational spreading of belts);
5. each plate's raster is updated by *forward* lookup (plate node j -> world node nearest Q_k j): nodes the plate
   still owns keep their values and receive only *increments* (collision, spreading); newly owned nodes are
   initialised from the world; nodes it lost are cleared. Crust is never resampled from itself, so 250 Myr of
   motion adds no interpolation blur.
6. plate motion: slab pull turns each plate's pole so that it moves toward its trenches and speeds it up with
   trench length (Forsyth & Uyeda 1975); continental area and collisions slow it.

Elevation here is isostatic only (ocean depth from age, GDH1; continents from Airy crustal thickness with water
loading below 0 m). Erosion, rifting, terrane transfer, hotspots and mantle swells are part 2 (step 6).
Times are in Myr (negative = before present), distances in m, speeds in cm/yr.

The simulator class; its methods are grouped by mechanism in start, composition, crust, surface, motion and events."""
import numpy as np

from planet_grid import fields
from planet_grid.jit import set_threads
from planet_grid.sphere_flexure import SphereFlexure
from planet_landscape import graph_landscape as gl

from planet_tectonics.crust_kernels import eclogite_loss, edge_spread
from planet_tectonics import crust_flow, ocean_area, slab_supply
from planet_tectonics.isostasy import loose_cap
from planet_tectonics.lithosphere import stretched_age, thickened_therm
from planet_tectonics.mantle import Mantle, check_mantle_params
from planet_tectonics.params import PARAMS
from planet_tectonics.start import StartMixin
from planet_tectonics.composition import CompositionMixin
from planet_tectonics.crust import CrustMixin
from planet_tectonics.surface import SurfaceMixin
from planet_tectonics.motion import MotionMixin
from planet_tectonics.events import EventsMixin


def _ratio(new, old):
    """new / old where old > 0, else 1 (a node's share of a column follows the column)."""
    return np.where(old > 0, np.clip(new, 0., None)/np.where(old > 0, old, 1.), 1.)


class PlateSim(StartMixin, CompositionMixin, CrustMixin, SurfaceMixin, MotionMixin, EventsMixin):
    """Plates on a planet_grid.sphere_graph.CubeSphere (n = 217 for 46 km)."""


    def __init__(self, graph, seed=1, n_plates=12, n_cont_plates=5, cont_fraction=.38, t0=-250., start='supercontinent',
                 params=None):
        self.g = graph
        self.p = {**PARAMS, **(params or {})}
        check_mantle_params(self.p)
        if self.p['mantle'] and self.p['flow_power'] == 'physical' and self.p['boundary_normal'] != 'ring':
            raise ValueError("Physical slab supply needs the same ring normal for pair, speed and direction")
        if self.p['arc_load_rule'] not in ('reset', 'carry'):
            raise ValueError("arc_load_rule must be 'reset' or 'carry'")
        if self.p['arc_load_rule'] == 'carry':
            if (self.p['remap_rule'] not in ('overlap', 'tent') or not self.p['thinning_local_isostasy']
                    or self.p['thickening_local_isostasy'] or self.p['water_load_rule'] != 'displaced'
                    or self.p['arc_to_continent_thick_m'] <= self.p['ocean_thick_m']):
                raise ValueError("arc_load_rule 'carry' needs a positive arc excess, overlap or tent remapping, "
                                 "displaced water and local compensation of thinning only")
        self.t = float(t0)
        self.t_start = float(t0)                         # K: split_rule 'earth' maps the time since the start onto Earth's
        self.rng = np.random.default_rng(seed)
        self.seed = seed                                 # the start's sediment draws from its own stream (seed, 9)
        set_threads(self.p['threads'])                  # the parallel kernels' threads (planet_grid.jit), as ducc0's
        self.bound = graph.diffusion_bound()
        self.h_min = graph.spacing_min()
        # loads are passed as mass per area (kg/m^2): subaerial loads displace mantle against air (rho_m), submarine
        # loads replace water and the depression fills with water (rho_m - rho_w)
        # Water feedback magnifies spurious deflection on under-resolved grids. Keep the historical
        # transforms for the older rules. At n=217 both transforms already fit the sample budget.
        flex = dict(rho_load=1., nthreads=self.p['threads'], limit_modes=self.p['water_load_rule'] == 'displaced')
        self.flex_dry = SphereFlexure.for_graph(graph, self.p['te_m'], rho_mantle=self.p['rho_mantle'], **flex)
        self.flex_wet = SphereFlexure.for_graph(graph, self.p['te_m'],
                                                rho_mantle=self.p['rho_mantle']-self.p['rho_water'], **flex)
        self.mantle = None
        if self.p['mantle']:
            mp = {k: self.p[k] for k in ('rho_mantle', 'rho_water', 'threads', 'slab_dip_deg',
                                         'lm_sink_mm_yr', 'flow_z_cut_km', 'flow_lmax', 'viscosity_file',
                                         'slab_alpha', 'flow_power', 'flow_placed', 'mantle_interface',
                                         'slab_transport')}
            plumes = np.random.default_rng([seed, 7])
            # Keep the hotspot stream at its historical 250 Ma offset (ten sets of 960 normal draws).
            plumes.standard_normal(9600)
            self.mantle = Mantle(graph, plumes, t0, params=mp)
        self.dyn = self.mantle.topography(t0) if self.mantle else np.zeros(graph.size)
        self.next_id = 0
        self.plates = []
        self.events = []
        self.ledger = dict.fromkeys(('new_nodes', 'holes', 'increments', 'collision_out', 'cont_subducted', 'cont_lost_other'), 0.)
        # sediment on continental crust (continental_sediment_volume), by cause; with continental_sediment its
        # change over a run equals the sum of these (tests/test_plates.py)
        self.sed_ledger = dict.fromkeys(('increments', 'arc_continent', 'new_nodes', 'holes', 'collision_out',
                                         'cont_subducted', 'merge'), 0.)
        self.erosion_totals = {'continental_eroded_m3': 0., 'continental_deposited_m3': 0., 'ocean_sediment_m3': 0.}
        self.margin_budget = {}  # counts of withdrawals recomputed after rifting and flow
        # continental area (flag) gained and lost by mechanism, m^2 (the area ledger; the rest of the net change is
        # nearest-node jitter, holes and merges, read as the residual)
        self.area_ledger = dict.fromkeys(('collision', 'subduction', 'rift', 'arc'), 0.)
        if start != 'supercontinent':
            raise NotImplementedError('only the supercontinent start exists so far (dispersed start: later)')
        self._init_supercontinent(n_plates, n_cont_plates, cont_fraction)
        self.compose_from_plates()
        if self.p['start_poles'] == 'forces':
            self._start_poles_from_forces()
        elif self.p['start_poles'] != 'random':
            raise ValueError(f"start_poles {self.p['start_poles']!r}: 'random' or 'forces'")
        self.area0 = float(graph.area[self.world['cont']].sum())
        self.commit_surface()                            # the start's sea level and map (pass 136)


    def _spread_crust(self, th, dt):
        """Lateral spreading on the specified donor columns, in metres."""
        g, p, w = self.g, self.p, self.world
        if p['crust_flow_rule'] != 'fitted':
            if p['crust_flow_rule'] not in ('channel', 'sheet', 'rey'):
                raise ValueError(f"crust_flow_rule {p['crust_flow_rule']!r}: 'fitted', 'channel', 'sheet' or 'rey'")
            return crust_flow.flow(self, th, dt)
        T = dt*1e6
        while T > 0:                                     # nonlinear: substeps follow the current largest diffusivity
            kap = p['crust_kappa_normal_m2_yr']+p['crust_kappa_m2_yr']*np.minimum(
                np.expm1(np.clip(th-p['collapse_thick_m'], 0, None)/p['collapse_scale_m']), p['collapse_max_factor'])
            kmax = kap[w['cont']].max() if w['cont'].any() else 0.
            if kmax <= 0:
                break
            h = min(T, .9/(kmax*self.bound))
            th = gl.diffuse_variable(th, w['cont'], kap, h, g.nbr, g.dist, g.axis, g.area)
            if p['collapse_edge'] and hasattr(self, 'btype'):
                kc = p['crust_kappa_m2_yr']*np.minimum(np.expm1(np.clip(th-p['collapse_thick_m'], 0, None)/p['collapse_scale_m']),
                                                     p['collapse_max_factor'])
                th1 = edge_spread(th, w['cont'], kc, np.clip(th-p['collapse_thick_m'], 0, None), self.owner,
                                  (~w['cont']) & (self.btype == 0), h, g.nbr, g.dist, g.axis, g.area)
                self.erosion_totals['edge_collapse_m3'] = self.erosion_totals.get('edge_collapse_m3', 0.)+float(
                    (np.maximum(th1-th, 0)*g.area)[~w['cont']].sum())
                th = th1
            T -= h
        return th

    def _funded_flow(self, before, rift, dt):
        """Keep simultaneous flow unless it would spend crust already given to a rift.

        Pay rifting first on each exhausted donor. Recompute the whole
        conservative flow since a smaller transfer can uncover another
        shortfall at a receiver. Only the accepted solve books its work.
        """
        start, unpaid = before, rift
        totals = self.erosion_totals.copy()
        while True:
            th = self._spread_crust(start, dt)
            over = th < -unpaid
            if not over.any():
                break
            self.erosion_totals.clear()
            self.erosion_totals.update(totals)
            if (unpaid[over] >= 0).any() or (before[over] < -rift[over]).any():
                raise ValueError('Rifting or flow alone exceeds available crust')
            budget = self.margin_budget
            budget['flow_overdraw_nodes'] = budget.get('flow_overdraw_nodes', 0)+int(over.sum())
            if start is before:
                start, unpaid = before.copy(), rift.copy()
            start[over] += unpaid[over]
            unpaid[over] = 0.
        if self.p['crust_flow_rule'] != 'fitted' and (observer := getattr(self, '_flow_observer', None)) is not None:
            observer(self, start, th, dt)
        return th, unpaid

    # ------------------------------------------------------------------ stepping
    def step(self):
        if self.p['claim_rule'] != 'local':
            return self._step()
        from planet_tectonics.contacts import LocalContacts
        if hasattr(self, '_contacts'):
            raise ValueError('Choose either simulated or prescribed contacts')
        self._contacts = LocalContacts(self)
        try:
            self._step()
            self.contact_stats = self._contacts.stats
            self._contact_tracks = self._contacts.tracks
        finally:
            del self._contacts

    def _step(self):
        g, p = self.g, self.p
        dt = p['dt_myr']
        self._forward_cache = {}                         # the forward maps of last step's rotations (_forward_nodes)
        physical = self.mantle is not None and p['flow_power'] == 'physical'
        if ocean_area.claim_rule(self) == 'footprint':
            ocean_area.measure(self)
        track = physical or p['claim_rule'] == 'local'
        if track:
            slab_supply.begin(self)
        for pl in self.plates:
            pl.Q = fields.rotation(pl.axis, pl.speed*1e-2*dt*1e6/g.radius)@pl.Q
        self.t += dt
        if self.mantle is not None:
            self.mantle.advance(self.t, dt)
            self._feed_slab_record(dt)
            wet = self.z_last < 0 if hasattr(self, 'z_last') and not self._continuous_mantle() else None
            self.dyn = self.mantle.topography(self.t, wet)
        idx, claimed = self._claims()
        self._claim_idx = idx                            # backarc_extension: plate raster node of each world node
        self._world_from(idx, claimed, record=True)
        w = self.world
        rift_dthick = self._rift()
        # lateral spreading of thick crust inside continents (conservative; increments only)
        before = w['thick'].copy()
        th, unpaid_rift = self._funded_flow(before, rift_dthick, dt)
        dthick = th-before+unpaid_rift
        transient = p['flow_geotherm'] == 'transient'
        if transient:                                    # flow_geotherm: flowing crust keeps its node's cold share
            cold = w['cold']*_ratio(th+unpaid_rift, before)
        thin = w['cont'] & (rift_dthick < 0) & (before > 0)
        if thin.any():                                   # C: uniform stretching thins the lithosphere with the crust
            ratio = np.clip((before[thin]+rift_dthick[thin])/before[thin], 0., 1.)
            w['therm'][thin] = self.t-stretched_age(self.t-w['therm'][thin], ratio, p)
            self.therm_changed |= thin
        th = th+unpaid_rift
        dsed = np.zeros(g.size)
        sub = self._subduction_thickening(th)
        if transient:                                    # margin shortening thickens cold (pure shear)
            cold = cold+np.where(w['cont'], np.maximum(sub, 0.), 0.)
        if p['belt_lithosphere'] == 'shorten':
            # C (journal 105): the crust margin shortening adds to the arc belt thickens its lithosphere by pure shear,
            # L -> L (T + dT) / T (bounded at the frame's top), as collisions do; those nodes are not reset this step
            bg = getattr(self, 'belt_gain', None)
            if p['lithosphere'] == 'thermal_age' and bg is not None and (bg > 0).any():
                w['therm'], bl = thickened_therm(w['therm'], th, np.where(w['cont'], bg, 0.), self.t, p)
                self.therm_changed |= bl
        elif p['belt_lithosphere'] != 'reset':
            raise ValueError(f"belt_lithosphere {p['belt_lithosphere']!r}: 'reset' or 'shorten'")
        if self.mantle is not None:
            vol = self.mantle.volcanic(self.t, dt)
            self.erosion_totals['volcanic_added_m3'] = self.erosion_totals.get('volcanic_added_m3', 0.)+float((vol*g.area).sum())
            sub = sub+vol
        dthick = dthick+sub
        th = th+sub
        if p['eclogite_rule'] == 'foundering':       # R: the root below the eclogite depth sinks (see PARAMS)
            ecl = eclogite_loss(th, w['cont'], p['eclogite_thick_m'], p['eclogite_tau_myr'], dt)
            dthick = dthick+ecl
            th = th+ecl
            self.erosion_totals['eclogite_foundered_m3'] = self.erosion_totals.get('eclogite_foundered_m3', 0.)-float((ecl*g.area).sum())
            if p['collision_lithosphere'] in ('thicken', 'material') and p['lithosphere'] == 'thermal_age':
                gone = w['cont'] & (ecl < 0)            # C: a foundering root takes its mantle lithosphere (delamination)
                w['therm'][gone] = self.t
                self.therm_changed |= gone
        elif p['eclogite_rule'] != 'none':
            raise ValueError(f"eclogite_rule {p['eclogite_rule']!r}: 'none' or 'foundering'")
        self.tectonic = dthick.copy()                    # tectonic thickening this step, m (no erosion); + collisions below
        carry = p['arc_load_rule'] == 'carry'
        if carry:
            initial_load = w['arc_load']
            w['arc_load'] = initial_load*np.minimum(1., _ratio(th, before))
        arc = (~w['cont']) & (th >= p['arc_to_continent_thick_m'])
        observer = getattr(self, '_arc_observer', None)
        trace = observer is not None and arc.any() and self.t % 5 == 0
        if trace:
            observer.before(self, th, arc)
        if arc.any():                                    # island arcs grown thick enough are continental crust
            self.area_ledger['arc'] += float(g.area[arc].sum())
            w['cont'] = w['cont'] | arc
            w['therm'][arc] = self.t                     # C: new continental crust, new lithosphere
            self.therm_changed |= arc
            self.new_continent = arc
            if carry:
                w['arc_load'][arc] = p['arc_to_continent_thick_m']-p['ocean_thick_m']
            if trace:
                observer.after(self, th, arc)
        else:
            self.new_continent = np.zeros(g.size, bool)
        if transient:                                    # a foundered root takes its cold part with it
            cold = np.minimum(cold, th)
        if p['erosion']:
            e_cont, dsed = self._erode(th)
            if carry:
                w['arc_load'] = np.maximum(0., w['arc_load']+np.minimum(e_cont, 0.))
            if trace:
                observer.deposit(dsed, arc)
            dthick = dthick+e_cont
            if transient:                                # eroding crust keeps its node's cold share
                cold = cold*_ratio(th+e_cont, th)
            th = th+e_cont
        dcold = None
        if transient:                                    # conduction warms it: the lithosphere's slowest mode
            tau = (crust_flow.lith_km(self)*1e3)**2/(np.pi**2*p['flow_kappa_thermal_m2_s'])/(3.15576e7*1e6)
            cold = np.where(w['cont'], np.clip(cold*np.exp(-dt/tau), 0., th), 0.)
            dcold = cold-w['cold']
            w['cold'] = cold
        w['thick'] = th
        if p['pelagic_m_myr'] > 0:
            pel = np.where(w['cont'], 0., p['pelagic_m_myr']*dt)
            dsed = dsed+pel
            self.erosion_totals['pelagic_m3'] = self.erosion_totals.get('pelagic_m3', 0.)+float((pel*g.area).sum())
        w['sed'] = w['sed']+dsed
        conv_t, conv_s = self._sediment_basins_to_continent()
        dthick = dthick+conv_t
        dsed = dsed+conv_s
        drock = None
        if p['sediment_rock'] == 'burial':           # cuts took rock; sediment buried below the loose cap lithifies
            r0 = w['rock']
            r = getattr(self, 'rock_after_erosion', None) if p['erosion'] else None
            sed = np.maximum(w['sed'], 0.)
            r = np.minimum(r0 if r is None else r, sed)
            r = np.maximum(r, sed-loose_cap(w['cont'], p))
            drock = r-r0
            w['rock'] = r
        extra = {} if dcold is None else {'dcold': dcold}
        if carry:
            # Losses return to the contributing material. New loads follow
            # the same discrete type conversion as their host columns.
            extra['darc'] = np.minimum(w['arc_load']-initial_load, 0.)
        self._update_rasters(dthick, idx, dsed, drock, **extra)
        if p['backarc_extension']:
            self._backarc_strips()
        self.plates = [pl for pl in self.plates if pl.mask.any()]
        if p['piece_rule'] == 'plates':
            self._separate_pieces()
        elif p['piece_rule'] != 'shared':
            raise ValueError(f"piece_rule {p['piece_rule']!r}: 'shared' or 'plates'")
        self._classify()
        if track:
            slab_supply.finish(self, deposit=physical)
        self._update_motion()
        self._merge_events()
        self._split_events()
        self.commit_surface()


    def commit_surface(self):
        """The step's committed surface (pass 136, journal 193): one solve on the finished step, loads under water by
        the level of the step's last solve, storing the sea level that holds the water volume; the map and the bulk
        sediment it returns are what state() reads until the next step. It is the solve state() made after every
        step before pass 136, so a run read once per step (scripts.simulate_plates) is unchanged and a run read any
        number of times follows that same trajectory. Call it again after changing the world or the parameters by hand."""
        self.loading_sea_level = getattr(self, 'sea_level', 0.)  # diagnostic for frozen surface replays
        z, sh = self._elevation_with_sediment()
        self._surface = (self.t, z, sh)


    def _feed_slab_record(self, dt):
        """Advance confirmed parcels or estimate supply from closing speed and boundary length."""
        from planet_tectonics.mantle_flow import thermal_mass_excess
        from planet_tectonics.motion import BOUNDARY_NODE_H
        g, p, w = self.g, self.p, self.world
        if p['flow_power'] == 'physical':
            # New arrivals are deposited after the material ledger closes at the end of a step.
            flow = self.mantle.flow
            flow.advance_record(dt, arrival=self.t)
            flow.record.merge(g, flow.z_cut)
            flow.update()
            return
        if hasattr(self, 'trench') and hasattr(self, 'b_normal'):
            rate = np.maximum(self.conv_rate, 0.)
            I = np.flatnonzero(self.trench & ~w['cont'] & (rate > 0) & (np.abs(self.b_normal).sum(1) > 0))
        else:
            I = np.zeros(0, np.int64); rate = np.zeros(g.size)
        age = self.t-dt-w['born'][I]                 # age at the last classification
        Ln = BOUNDARY_NODE_H*np.sqrt(g.area.mean())
        mass = thermal_mass_excess(age, p['rho_mantle'], p['rho_water'])*rate[I]*dt*1e6*Ln
        self.mantle.subduct(self.t, dt, g.xyz[I], self.b_normal[I] if I.size else np.zeros((0, 3)), mass, rate[I])


    def run(self, years_myr, callback=None, every=None):
        steps = int(round(years_myr/self.p['dt_myr']))
        for s in range(steps):
            self.step()
            if callback is not None and every and (s+1) % every == 0:
                callback(self)
        return self


    # ------------------------------------------------------------------ outputs
    def state(self):
        """World fields at the current time (node vectors). A read: the elevation is the step's committed surface
        (commit_surface), and nothing on the instance changes (pass 136)."""
        w = self.world
        ocean_age = np.where(w['cont'], np.nan, self.t-w['born'])
        t, elev, sediment_bulk = self._surface
        sea = getattr(self, 'sea_level', 0.)
        loading = self.loading_sea_level
        if t != self.t:                                  # the world was stepped by hand past the last commit
            loading = sea
            elev, sediment_bulk, sea = self.surface()
            sea = 0. if sea is None else sea
        dyn = self._mantle_displacement(elev, sea, loading)
        out = {'time_myr': self.t, 'plate_id': self.owner.astype(np.int32), 'continental': w['cont'],
                'crust_thickness_m': w['thick'].astype(np.float32), 'crust_age_myr': (self.t-w['born']).astype(np.float32),
                'ocean_age_myr': ocean_age.astype(np.float32), 'orogeny_age_myr': (self.t-w['orog']).astype(np.float32),
                'lithosphere_age_myr': np.where(w['cont'], self.t-w['therm'], np.nan).astype(np.float32),
                'boundary_type': self.btype if hasattr(self, 'btype') else np.zeros(self.g.size, np.int8),
                'convergence_mm_yr': (self.conv_rate*1e3).astype(np.float32) if hasattr(self, 'conv_rate') else np.zeros(self.g.size, np.float32),
                'elevation_m': elev.astype(np.float32), 'sediment_m': w['sed'].astype(np.float32),
                'sediment_bulk_m': sediment_bulk.astype(np.float32),
                'dynamic_topography_m': dyn.astype(np.float32), 'new_crust': self.new_crust,
                'sea_level_m': np.float32(sea),
                'tectonic_thickening_m': getattr(self, 'tectonic', np.zeros(self.g.size)).astype(np.float32)}
        if self.p['sediment_rock'] != 'none':           # the sediment's lithified part, solid m
            out['sediment_rock_m'] = w['rock'].astype(np.float32)
        if self.p['flow_geotherm'] == 'transient':      # the thickening not yet warmed, at the step's end
            out['cold_m'] = w['cold'].astype(np.float32)
        fl = self.mantle.flow if self.mantle is not None else None
        if fl is not None:                           # D: the flow's coefficients and the record's profile
            rec = fl.record
            young = (rec.z >= fl.z_cut) & (self.t-rec.born < 100.)
            near = np.zeros(self.g.size, np.float32)
            if young.any():
                np.add.at(near, fields.nearest_nodes(self.g, rec.pos[young]), rec.mass[young].astype(np.float32))
            out.update({'dynamic_topography_air_m': self.mantle.topography(self.t).astype(np.float32),   # no water factor
                        'flow_lmax': np.int32(fl.lmax), 'flow_topography_alm_m': fl.H.astype(np.complex64),
                        'flow_velocity_alm_m_yr': fl.V.astype(np.complex64),
                        'slab_mass_young_kg': near,
                        'slab_mass_by_layer_kg': rec.mass_by_layer(fl.z_cut, len(fl.radii)),
                        'slab_record_kg': np.array([rec.deposited_kg, rec.total_mass(), rec.exited_kg])})
            if fl.target_power is not None:          # the flow's own power before applying the spectral rule
                out['flow_power_raw_m2'] = fl.raw_power.copy()
        return out


    def plate_table(self):
        g = self.g
        rows = []
        for pl in self.plates:
            own = self.owner == pl.id
            rows.append({'id': pl.id, 'area_km2': float(g.area[own].sum()/1e6), 'continental_km2': float(g.area[own & self.world['cont']].sum()/1e6),
                         'speed_cm_yr': pl.speed, 'axis': pl.axis.tolist(), 'Q': pl.Q.tolist()})
        return rows


    def continental_volume(self):
        """Continental crust volume held by the plates (m^3), including crust hidden under another plate."""
        a = self.g.area
        return float(sum((a*pl.thick*(pl.mask & pl.cont)).sum() for pl in self.plates))


    def _plate_cont_sed(self, pl):
        return float((self.g.area*pl.sed.astype(np.float64)*(pl.mask & pl.cont)).sum())


    def continental_sediment_volume(self):
        """Sediment on continental crust held by the plates (m^3), including crust hidden under another plate. Without
        continental_sediment this is only ocean-floor sediment carried onto crust that became continental (arcs)."""
        return float(sum(self._plate_cont_sed(pl) for pl in self.plates))


    def pinholes(self):
        """New-crust nodes more than 2.5 cells from any plate boundary: holes inside a plate (should be ~0). Ridge crust
        is always next to the boundary it opened at."""
        return int(self.pinhole_mask().sum())


    def pinhole_mask(self):
        """The world nodes pinholes() counts (this step's new crust > 2.5 cells from every plate boundary)."""
        g = self.g
        nb = np.where(g.nbr >= 0, g.nbr, np.arange(g.size)[:, None])
        edge = (self.owner[nb] != self.owner[:, None]).any(1)
        d = gl.distance_to(edge, g.nbr, g.dist, 3*np.sqrt(g.area.mean()))
        return self.new_crust & (d > 2.5*np.sqrt(g.area.mean()))
