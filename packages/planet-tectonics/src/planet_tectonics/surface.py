"""PlateSim, surface: coarse erosion on the composed surface and the isostatic and flexural elevation."""
from functools import cached_property

import numpy as np

from planet_landscape import graph_landscape as gl
from planet_tectonics import shelf as shelf_mod

from planet_tectonics.isostasy import bulk_thickness, ocean_depth, sea_level_for_volume, sediment_column
from planet_tectonics.lithosphere import elevation_term, submerged_increment, water_loaded_term
from planet_tectonics.deep_crust import densified_mass


def displaced_surface(base, height, mass, rm, rw, flex_dry, flex_wet):
    """Flex the plate under the added column and the change in water mass (all heights relative to the loading sea).

    base already carries its own water. At local balance each metre below sea level counts as (rm-rw)/rm
    metres of dry elevation. Use that balance to predict the water depth after loading, then correct for the
    depth change caused by nonlocal bending. The correction uses the wet response because further subsidence
    in water adds its own load. One correction approximates the feedback near a moving shore.
    """
    k = rm/(rm-rw)
    submerged = np.minimum(base, 0.)
    air = np.maximum(base, 0.) + submerged/k + height - mass/rm
    predicted = k*np.minimum(air, 0.)
    z = base + height - flex_dry.deflection(mass + rw*(submerged - predicted))
    return z - flex_wet.deflection(rw*(predicted - np.minimum(z, 0.)))


class SurfaceMixin:
    """PlateSim, surface: coarse erosion on the composed surface and the isostatic and flexural elevation."""

    def _continuous_mantle(self):
        rule = self.p.get('mantle_water_rule', 'lagged')
        if rule not in ('lagged', 'continuous'):
            raise ValueError(f"mantle_water_rule {rule!r}: 'lagged' or 'continuous'")
        return rule == 'continuous' and self.p['mantle'] and self.p['dyn_rule'] in ('measured', 'slabs')

    def _mantle_displacement(self, elevation, sea, loading):
        """Recover the final mantle increment on the solved surface, without another flexure solve."""
        if not self._continuous_mantle():
            return self.dyn
        return -submerged_increment(elevation+sea-loading, -self.dyn, self.p)

    @cached_property
    def _shelf_edges(self):
        return shelf_mod.shelf_edges(self.g)

    def _erode(self, thick):
        """Coarse erosion over one plate step: the landscape model's surface processes (graph_landscape.surface_step)
        on the flexural-isostatic elevation, in erosion_substeps steps. Returns the change of crust thickness
        (continental: erosion < 0, and without continental_sediment sediment deposited on continental crust > 0;
        oceanic, with ocean_crust_erosion: erosion below the sediment, <= 0) and of sediment (ocean floor, and with
        continental_sediment continental crust too: deposits > 0, erosion of the sediment first). Their sum times area
        is 0 (surface_step is closed)."""
        g, p, w = self.g, self.p, self.world
        if p['kernel_units'] == 'column':
            return self._erode_column(thick)
        if p['kernel_units'] != 'surface':
            raise ValueError(f"kernel_units {p['kernel_units']!r}: 'surface' or 'column'")
        z0 = self._elevation_with_sediment(thick, w['sed'])[0]   # a solve of the step: stores its sea level
        self.z_last = z0                                 # dyn_rule 'slabs' water-loads the flow where this is < 0
        lp = {**gl.DEFAULTS, 'K': gl.DEFAULTS['K']*p['erosion_K_factor'], 'Sc': p['erosion_Sc'],
              'Kd': gl.DEFAULTS['Kd']*p['erosion_Kd_factor'], 'open_edges': False, 'theta': p['erosion_theta']}
        if p['marine_diffusion'] == 'none':          # the kernel's uniform marine diffusion off (journal 130)
            lp['Kd_marine'] = 0.
        elif p['marine_diffusion'] != 'uniform':
            raise ValueError(f"marine_diffusion {p['marine_diffusion']!r}: 'uniform' or 'none'")
        since = np.where(np.isnan(w['orog']), np.inf, self.t-w['orog'])
        erod = p['stable_erodibility']+(1-p['stable_erodibility'])*np.exp(-np.clip(since, 0, None)/p['orogen_erodibility_tau_myr'])
        K = lp['K']*np.where(w['cont'], erod, 1.)
        seed = z0 < -1500.
        dt = p['dt_myr']*1e6/p['erosion_substeps']
        z = z0.copy()
        fallback = np.ones(g.size, bool)
        shelf_on = p['shelf_kappa_m2_yr'] > 0
        keep = p['keep_deep_sediment']
        deep = np.zeros(g.size)
        wedge_top = self._wedge_top(thick) if p['margin_wedge'] else None
        rule = p['sediment_entrainment']
        if rule not in ('bedrock', 'cover'):
            raise ValueError(f"sediment_entrainment {rule!r}: 'bedrock' or 'cover'")
        cover = np.maximum(w['sed'], 0.) if rule == 'cover' else None    # loose sediment (journal 110)
        rock = None
        if p['sediment_rock'] == 'burial':          # only the loose top is cover; rock erodes by the bedrock law
            if rule != 'cover':
                raise ValueError("sediment_rock 'burial' needs sediment_entrainment 'cover'")
            rock = np.clip(w['rock'], 0., np.maximum(w['sed'], 0.))
            cover = np.maximum(w['sed'], 0.)-rock
        elif p['sediment_rock'] != 'none':
            raise ValueError(f"sediment_rock {p['sediment_rock']!r}: 'none' or 'burial'")
        for _ in range(p['erosion_substeps']):
            zs = z
            r = gl.surface_step(g, z, seed, None, fallback, K, lp, dt, self.h_min, self.bound, keep_deep=keep,
                                wedge_top=wedge_top, cover=cover)
            z = r['z']
            if wedge_top is not None:
                self.erosion_totals['margin_wedge_m3'] = self.erosion_totals.get('margin_wedge_m3', 0.)+float(
                    r['wedge_m3'].sum())
            if keep and r['deep_m3'].any():          # turbidites: fill the sea-floor lows from the bottom up
                deep += r['deep_m3']
                if wedge_top is None:
                    z = gl.fill_and_spill(z, r['deep_m3'], g.nbr, g.area)
                else:                                # S: the turbidite path builds the wedge on its way down too
                    z, wv = gl.fill_and_spill(z, r['deep_m3'], g.nbr, g.area, wedge_top, return_wedge=True)
                    self.erosion_totals['margin_wedge_m3'] += float(wv.sum())
                    self.erosion_totals['margin_wedge_spill_m3'] = self.erosion_totals.get(
                        'margin_wedge_spill_m3', 0.)+float(wv.sum())
            if shelf_on:                             # wave planation and coastal retreat (planet_tectonics.shelf)
                ocean = gl.connected_ocean(z, seed, g.nbr)
                avail = np.where(w['cont'], 1e9, np.clip(w['sed']+z-z0, 0, None))
                z, _, off = shelf_mod.shelf_step(g, z, ocean, avail, p['shelf_kappa_m2_yr'], p['shelf_wave_base_m'],
                                                 p['cliff_retreat_m_yr'], dt, edges=self._shelf_edges)
                self.erosion_totals['shelf_off_land_m3'] = self.erosion_totals.get('shelf_off_land_m3', 0.)+off
            if cover is not None:                    # the cover follows the surface: deposits add, erosion takes it first
                if rock is not None:                 # a cut below the loose cover takes the rock next
                    rock = np.maximum(rock-np.maximum(-(cover+z-zs), 0.), 0.)
                cover = np.maximum(cover+z-zs, 0.)
        self.erosion_totals['deep_sea_sediment_m3'] = self.erosion_totals.get('deep_sea_sediment_m3', 0.)+float(deep.sum())
        self.rock_after_erosion = rock                 # sediment_rock: the rock left by this step's cuts (None if off)
        dz = z-z0
        cont = w['cont']
        a = g.area
        # surface change on continental nodes (sediment and crust together): the totals keep their meaning
        dz_cont = np.where(cont, dz, 0.)
        self.erosion_totals['continental_eroded_m3'] += float((np.minimum(dz_cont, 0)*a).sum())
        self.erosion_totals['continental_deposited_m3'] += float((np.maximum(dz_cont, 0)*a).sum())
        # the part deposited on continental crust under the sea (shelves, drowned margins): delivered to the sea in
        # Earth's sense (river delivery, 4-8 km^3/yr), so scripts.sweep_plates counts it as export
        self.erosion_totals['continental_deposited_submerged_m3'] = self.erosion_totals.get(
            'continental_deposited_submerged_m3', 0.)+float((np.maximum(dz_cont, 0)*a)[z0 <= 0].sum())
        if p['continental_sediment']:                # deposits are sediment everywhere; erosion takes sediment first
            dsed = np.maximum(dz, -w['sed'])
            e_cont = np.where(cont, dz-dsed, 0.)
            self.erosion_totals['continental_sediment_m3'] = self.erosion_totals.get('continental_sediment_m3', 0.)+float(
                (dsed*a)[cont].sum())
            dsed_oc = np.where(cont, 0., dsed)
        else:                                        # deposits on continental crust become crust
            e_cont = dz_cont
            dsed = dsed_oc = np.where(cont, 0., np.maximum(dz, -w['sed']))
        self.erosion_totals['continental_crust_eroded_m3'] = self.erosion_totals.get('continental_crust_eroded_m3', 0.)+float(
            (np.minimum(e_cont, 0)*a).sum())
        self.erosion_totals['ocean_sediment_m3'] += float((dsed_oc*a).sum())
        if p['ocean_crust_erosion']:                 # cut below the sediment: from the oceanic crust (closes the ledger)
            e_oc = np.where(cont, 0., np.maximum(np.minimum(dz+w['sed'], 0.), -thick))
            self.erosion_totals['ocean_crust_eroded_m3'] = self.erosion_totals.get('ocean_crust_eroded_m3', 0.)+float(
                (e_oc*a).sum())
            self.erosion_totals['ocean_crust_eroded_subaerial_m3'] = self.erosion_totals.get(
                'ocean_crust_eroded_subaerial_m3', 0.)+float((e_oc*a)[z0 > 0].sum())
            normal = (z0 > 0) & (thick < p['ocean_thick_m']+1000.)    # the old leak: normal oceanic crust above sea
            self.erosion_totals['ocean_crust_eroded_subaerial_normal_m3'] = self.erosion_totals.get(
                'ocean_crust_eroded_subaerial_normal_m3', 0.)+float((e_oc*a)[normal].sum())
            under = (z0 <= 0) & (thick < p['ocean_thick_m']+1000.)   # pass 144: normal oceanic crust cut under the sea
            self.erosion_totals['ocean_crust_eroded_submerged_normal_m3'] = self.erosion_totals.get(
                'ocean_crust_eroded_submerged_normal_m3', 0.)+float((e_oc*a)[under].sum())
            e_cont = e_cont+e_oc
        return e_cont, dsed


    def _erode_column(self, thick):
        """_erode with the surface processes carrying solid volume (kernel_units 'column', pass 132, journal 186).
        Each node's column state y within the step is its solid sediment (m), or below the sediment's base minus the
        crust cut; its surface is the base plus the bulk height of y under the model's compaction law. Every process
        moves solid; its laws act on the bulk surface; after every process the surface is reset to the column. At the
        end the sediment is max(y, 0) and the crust change min(y, 0): the surface before isostasy is the one the
        kernels set, and the solid ledger closes exactly."""
        g, p, w = self.g, self.p, self.world
        if p['sediment_entrainment'] != 'cover' or not p['continental_sediment'] or not p['ocean_crust_erosion']:
            raise ValueError("kernel_units 'column' needs sediment_entrainment 'cover', continental_sediment and "
                             "ocean_crust_erosion")
        if p['sediment_rock'] not in ('none', 'burial'):
            raise ValueError(f"sediment_rock {p['sediment_rock']!r}: 'none' or 'burial'")
        if p['lake_fill_rule'] not in ('linear', 'exact', 'coupled'):
            raise ValueError(f"lake_fill_rule {p['lake_fill_rule']!r}: 'linear', 'exact' or 'coupled'")
        cont = w['cont']
        z0 = self._elevation_with_sediment(thick, w['sed'])[0]   # a solve of the step: stores its sea level
        self.z_last = z0
        lp = {**gl.DEFAULTS, 'K': gl.DEFAULTS['K']*p['erosion_K_factor'], 'Sc': p['erosion_Sc'],
              'Kd': gl.DEFAULTS['Kd']*p['erosion_Kd_factor'], 'open_edges': False, 'theta': p['erosion_theta']}
        if p['marine_diffusion'] == 'none':
            lp['Kd_marine'] = 0.
        elif p['marine_diffusion'] != 'uniform':
            raise ValueError(f"marine_diffusion {p['marine_diffusion']!r}: 'uniform' or 'none'")
        since = np.where(np.isnan(w['orog']), np.inf, self.t-w['orog'])
        erod = p['stable_erodibility']+(1-p['stable_erodibility'])*np.exp(-np.clip(since, 0, None)/p['orogen_erodibility_tau_myr'])
        K = lp['K']*np.where(cont, erod, 1.)
        seed = z0 < -1500.
        dt = p['dt_myr']*1e6/p['erosion_substeps']
        fallback = np.ones(g.size, bool)
        keep = p['keep_deep_sediment']
        deep = np.zeros(g.size)
        wedge_top = self._wedge_top(thick) if p['margin_wedge'] else None
        if p['sediment_compaction']:
            phi0 = np.where(cont, p['phi0_continent'], p['phi0_ocean'])
            c_km = np.where(cont, p['compaction_c_continent_per_km'], p['compaction_c_ocean_per_km'])
        else:                                        # sediment at its bulk: one metre of solid is one of surface
            phi0 = np.zeros(g.size)
            c_km = np.full(g.size, p['compaction_c_continent_per_km'])
        lp['exact_lakes'] = p['lake_fill_rule'] != 'linear'
        lp['coupled_lakes'] = p['lake_fill_rule'] == 'coupled'
        c_m = c_km/1e3
        sed0 = np.maximum(w['sed'], 0.)
        y = sed0.copy()                              # the column state (solid sediment, or minus the crust cut)
        base = z0-sediment_column(w['sed'], cont, p)[0]
        rock = np.clip(w['rock'], 0., sed0) if p['sediment_rock'] == 'burial' else np.zeros(g.size)

        def surface_of(y):
            return base+np.where(y > 0., bulk_thickness(y, phi0, c_km), y)

        def per_solid(z):                            # bulk per solid where a node loses / gains
            hc = z-base
            at = 1./(1.-phi0*np.exp(-c_m*np.maximum(hc, 0.)))
            return hc, np.where(hc > 0., at, 1.), np.where(hc >= 0., at, 1.)

        z = surface_of(y)
        # Local replay hook. An intermediate surface solve changes the
        # height seen by routing, while the process ledger measures cuts
        # and deposits on the original (unflexed during erosion) base.
        observe = getattr(self, '_erosion_substep', None)
        initial_base = base
        for i in range(p['erosion_substeps']):
            if observe is not None:
                update = observe(i, thick, y, base, z)
                if update is not None:
                    base = update
                    z = surface_of(y)
            hc, b_ero, b_dep = per_solid(z)
            cover = bulk_thickness(np.maximum(y, 0.)-rock, phi0, c_km)
            r = gl.surface_step(g, z, seed, None, fallback, K, lp, dt, self.h_min, self.bound, keep_deep=keep,
                                wedge_top=wedge_top, cover=cover,
                                column={'hc': hc, 'phi0': phi0, 'c': c_m, 'b_ero': b_ero, 'b_dep': b_dep})
            y = y+r['solid']
            z = surface_of(y)
            if wedge_top is not None:
                self.erosion_totals['margin_wedge_m3'] = self.erosion_totals.get('margin_wedge_m3', 0.)+float(
                    r['wedge_m3'].sum())
            if keep and r['deep_m3'].any():          # turbidites (solid volume) fill the sea-floor lows
                deep += r['deep_m3']
                _, _, b_dep = per_solid(z)
                a_dep = g.area/b_dep
                if wedge_top is None:
                    zf = gl.fill_and_spill(z, r['deep_m3'], g.nbr, a_dep)
                else:
                    zf, wv = gl.fill_and_spill(z, r['deep_m3'], g.nbr, a_dep, wedge_top, return_wedge=True)
                    self.erosion_totals['margin_wedge_m3'] += float(wv.sum())
                    self.erosion_totals['margin_wedge_spill_m3'] = self.erosion_totals.get(
                        'margin_wedge_spill_m3', 0.)+float(wv.sum())
                y = y+(zf-z)/b_dep
                z = surface_of(y)
            if p['shelf_kappa_m2_yr'] > 0:
                ocean = gl.connected_ocean(z, seed, g.nbr)
                hc, b_ero, b_dep = per_solid(z)
                avail = np.where(cont, 1e9, np.maximum(hc, 0.))
                _, _, off, s = shelf_mod.shelf_step_column(g, z, ocean, avail, p['shelf_kappa_m2_yr'],
                                                           p['shelf_wave_base_m'], p['cliff_retreat_m_yr'], dt,
                                                           b_ero, b_dep, edges=self._shelf_edges)
                self.erosion_totals['shelf_off_land_m3'] = self.erosion_totals.get('shelf_off_land_m3', 0.)+off
                y = y+s
                z = surface_of(y)
            rock = np.minimum(rock, np.maximum(y, 0.))   # a cut below the loose cover takes the rock
        self.erosion_totals['deep_sea_sediment_m3'] = self.erosion_totals.get('deep_sea_sediment_m3', 0.)+float(deep.sum())
        self.rock_after_erosion = rock if p['sediment_rock'] == 'burial' else None
        if base is not initial_base:
            base = initial_base
            z = surface_of(y)
        dz = z-z0
        self.erode_dz = dz                           # the kernels' surface change this step (before isostasy)
        a = g.area
        dz_cont = np.where(cont, dz, 0.)
        self.erosion_totals['continental_eroded_m3'] += float((np.minimum(dz_cont, 0)*a).sum())
        self.erosion_totals['continental_deposited_m3'] += float((np.maximum(dz_cont, 0)*a).sum())
        self.erosion_totals['continental_deposited_submerged_m3'] = self.erosion_totals.get(
            'continental_deposited_submerged_m3', 0.)+float((np.maximum(dz_cont, 0)*a)[z0 <= 0].sum())
        dsed = np.maximum(y, 0.)-w['sed']
        cut = np.minimum(y, 0.)
        e_cont = np.where(cont, cut, 0.)
        self.erosion_totals['continental_sediment_m3'] = self.erosion_totals.get('continental_sediment_m3', 0.)+float(
            (dsed*a)[cont].sum())
        dsed_oc = np.where(cont, 0., dsed)
        self.erosion_totals['continental_crust_eroded_m3'] = self.erosion_totals.get('continental_crust_eroded_m3', 0.)+float(
            (e_cont*a).sum())
        self.erosion_totals['ocean_sediment_m3'] += float((dsed_oc*a).sum())
        e_oc = np.where(cont, 0., np.maximum(cut, -thick))
        self.erosion_totals['ocean_crust_eroded_m3'] = self.erosion_totals.get('ocean_crust_eroded_m3', 0.)+float(
            (e_oc*a).sum())
        self.erosion_totals['ocean_crust_eroded_subaerial_m3'] = self.erosion_totals.get(
            'ocean_crust_eroded_subaerial_m3', 0.)+float((e_oc*a)[z0 > 0].sum())
        normal = (z0 > 0) & (thick < p['ocean_thick_m']+1000.)
        self.erosion_totals['ocean_crust_eroded_subaerial_normal_m3'] = self.erosion_totals.get(
            'ocean_crust_eroded_subaerial_normal_m3', 0.)+float((e_oc*a)[normal].sum())
        under = (z0 <= 0) & (thick < p['ocean_thick_m']+1000.)       # pass 144 (journal 201): booked; the basement
        self.erosion_totals['ocean_crust_eroded_submerged_normal_m3'] = self.erosion_totals.get(   # check reads it
            'ocean_crust_eroded_submerged_normal_m3', 0.)+float((e_oc*a)[under].sum())
        return e_cont+e_oc, dsed


    def _wedge_top(self, thick):
        """S, the margin wedge (sixty-first pass, journal 83): the ceiling (m, relative to sea level) up to which the
        sediment that overflows the graded shelf is deposited on its way down (marine_sediment_kept's path, and the
        steepest path from every pit and spill point in fill_and_spill: the overflow's paths at 46 km mostly end in
        shallow pits on drowned margins first), before any rest fills the sea-floor lows. It is Earth's measured profile seaward of passive continental edges on this grid (margin_wedge_profile:
        ETOPO p50 depth by distance from the label-free continent, CRUST1.0 crust + sediment >= 20 km, on ocean nodes
        > 300 km from any Bird boundary; journal 82 section 4), linear between the bins' centres and flat outside them,
        to margin_wedge_max_km. It applies where it was measured: off the continent (column < margin_wedge_edge_m)
        and farther than margin_wedge_boundary_km from any plate boundary (last classification). Elsewhere -1e9 (no
        room beyond the shelf, as without it)."""
        g, p, w = self.g, self.p, self.world
        sh = sediment_column(w['sed'], w['cont'], p)[0]
        col = thick+np.where(w['cont'] & (not p['continental_sediment']), 0., sh)
        edge = col >= p['margin_wedge_edge_m']
        dmax = p['margin_wedge_max_km']*1e3
        dc = gl.distance_to(edge, g.nbr, g.dist, dmax)
        bt = getattr(self, 'btype', None)
        if bt is not None and (bt != 0).any():
            far = gl.distance_to(bt != 0, g.nbr, g.dist, p['margin_wedge_boundary_km']*1e3) > p['margin_wedge_boundary_km']*1e3
        else:
            far = np.ones(g.size, bool)
        km, depth = np.array(p['margin_wedge_profile'], np.float64).T
        top = np.interp(dc/1e3, km, depth)
        return np.where(~edge & far & (dc <= dmax), top, -1e9)


    def elevation(self, thick=None, sed=None):
        """Elevation (m) with flexural isostasy on an elastic plate (Te).

        Continental crust: its thickness anomaly (relative to cont_ref_thick_m, which stands at cont_ref_elev_m) is a
        load of density rho_crust against the mantle. Ocean floor: thermal subsidence with age (ocean_depth_rule: GDH1, or Earth's measured floor); its crust
        anomaly (arcs, plateaus) and sediment are submarine loads of density (rho - rho_water) against
        (rho_mantle - rho_water), so a basin filled to sea level holds ~2.5x its depth of sediment, as on Earth.
        Long wavelengths reduce to Airy isostasy; valleys and single belts are partly held up by the plate.
        A thinned continental column below sea level is water-loaded (its own Airy depth only, not its neighbours').
        water_load_rule 'column': only where the whole local column (crust, root, sediment) stands below sea level.
        'displaced' loads the change of water depth relative to the locally balanced basement (displaced_surface).
        With thinning_local_isostasy, continental crust thinner than cont_ref_thick_m stands at that local Airy depth
        (plus the deflection from other loads) and is no negative load on the plate. With continental_sediment, the
        sediment on continental crust adds its thickness and loads the plate (rho_sediment; against water where its
        top is below sea level). With sediment_compaction the sediment's height and mass are those of a compacting
        column (sediment_column): bulk height on the surface, solid mass and pore water in the load.

        A read (pass 136, journal 193): it loads water by the stored sea level and returns the surface against the
        level that holds the water volume, and stores nothing. surface() also returns that level.
        """
        return self.surface(thick, sed)[0]

    def _elevation_with_sediment(self, thick=None, sed=None):
        """A solve inside the physical step (the erosion kernels, the basin conversion, the step's committed end):
        as surface(), and stores the level it finds as the sea level the next solve loads water by. Returns the
        elevation and the bulk sediment thickness used to compute it."""
        z, sh, level = self.surface(thick, sed)
        if level is not None:
            self.sea_level = level
        return z, sh

    def surface(self, thick=None, sed=None):
        """A read: (elevation relative to sea level, bulk sediment thickness, sea level on the datum) of the given or
        current columns. Loads sit under water by the stored sea level (the previous solve's: one lagged iterate per
        solve); the returned level holds water_volume_km3 below the surface it computes (None, and the elevation on
        the datum, when water_volume_km3 is None). Changes nothing on the instance."""
        p, w = self.p, self.world
        thick = w['thick'] if thick is None else thick
        sed = w['sed'] if sed is None else sed
        cont = w['cont']
        rc, rm, rw = p['rho_crust'], p['rho_mantle'], p['rho_water']
        sh, sm_dry, sm_wet = sediment_column(sed, cont, p)       # height, dry mass, submerged excess mass (per area)
        anomaly = np.where(cont, thick-p['cont_ref_thick_m'], thick-p['ocean_thick_m'])
        ocean_age = np.where(cont, 0., self.t-w['born'])
        s0 = getattr(self, 'sea_level', 0.)                     # previous sea level on the datum (loads use it)
        floor = -ocean_depth(ocean_age, p)                      # the floor's basement level from its age (ocean_depth_rule)
        # thinning_local_isostasy: the thinned part (negative anomaly) of continental crust stands at its local Airy
        # level and is no load on the plate; the thickened part loads it as before
        thin = np.where(cont, np.minimum(anomaly, 0.), 0.) if p['thinning_local_isostasy'] else 0.
        if p.get('arc_load_rule') == 'carry':
            # The basement is T minus the surviving arc. Only the excess of
            # that basement over the continental reference adds a second load.
            supported = np.minimum(w['arc_load'], np.maximum(thick, 0.))
            thin = np.where(cont, np.minimum(anomaly-supported, 0.), 0.)
        # thickening_local_isostasy (pass 124, journal 177): the thickened part (positive anomaly) of continental crust
        # and its densified root stand at their local Airy level too, and are no load on the plate (crust thickens in
        # weak deforming belts, where its root forms in local balance); sediment and ocean loads keep the plate
        thick_local = p.get('thickening_local_isostasy', False)
        if thick_local:
            thin = thin+np.where(cont, np.maximum(anomaly, 0.), 0.)
        load = anomaly-thin
        # crust_density_rule 'pressure': the densified lower crust's excess mass (kg/m^2), a dry load on the plate; its
        # overburden is the column's own sediment (none without continental_sediment, which leaves that sediment out)
        sed_over = np.where(cont, sm_dry, 0.) if p['continental_sediment'] else np.zeros_like(anomaly)
        dense = densified_mass(thick, sed_over, cont, p) if p.get('crust_density_rule', 'uniform') != 'uniform' else None
        if p.get('water_load_rule') == 'displaced':
            base = p['cont_ref_elev_m']+thin*(rm-rc)/rm-s0
            height = load+(sh if p['continental_sediment'] else np.where(cont, 0., sh))
            mass = rc*load+np.where(cont, sed_over, sm_dry)
            if dense is not None:
                if thick_local:
                    base = base-dense/rm
                else:
                    mass = mass+dense
            base = np.where(cont, np.where(base < 0., base*rm/(rm-rw), base), floor-s0)
            z = s0+displaced_surface(base, height, mass, rm, rw, self.flex_dry, self.flex_wet)
        else:
            z = self._column_surface(cont, anomaly, thin, load, floor, sh, sm_dry, sm_wet, dense, s0)
        continuous = self._continuous_mantle()
        if p['lithosphere'] == 'thermal_age':            # C: the mantle lithosphere's thermal state, locally compensated
            dl = np.where(cont, elevation_term(self.t-w['therm'], p), 0.)
            z = z+water_loaded_term(z, dl, p, 0. if continuous else self.dyn, s0)
        elif p['lithosphere'] != 'none':
            raise ValueError(f"lithosphere {p['lithosphere']!r}: 'none' or 'thermal_age'")
        z = z+(submerged_increment(z-s0, self.dyn, p) if continuous else self.dyn)
        if p['water_volume_km3'] is None:
            return z, sh, None
        level = sea_level_for_volume(z, self.g.area, p['water_volume_km3']*1e9)
        return z-level, sh, level

    def _column_surface(self, cont, anomaly, thin, load, floor, sh, sm_dry, sm_wet, dense, s0):
        """Whole-column water decisions used by the 'column' and 'parts' rules."""
        p = self.p
        rc, rm, rw = p['rho_crust'], p['rho_mantle'], p['rho_water']
        thick_local = p.get('thickening_local_isostasy', False)
        above = (floor+anomaly+sh) > s0        # oceanic crust built above sea level (arcs, fills)
        own_airy = p['cont_ref_elev_m']+anomaly*(rm-rc)/rm-s0
        if dense is not None:
            own_airy = own_airy-dense/rm
        # continental_sediment: sediment on continental crust is a load like ocean-floor sediment, dry where its top
        # (on the crust's own water-loaded Airy level, the ocean rule's counterpart) stands above sea level
        zero = np.zeros_like(anomaly)
        cs = np.where(cont, sh, 0.) if p['continental_sediment'] else zero
        cs_dry = np.where(cont, sm_dry, 0.) if p['continental_sediment'] else zero
        cs_wet = np.where(cont, sm_wet, 0.) if p['continental_sediment'] else zero
        rule = p.get('water_load_rule', 'parts')
        if rule == 'column':     # one decision: the column's air-loaded local level against sea level (1-D Airy)
            wet_col = cont & (own_airy+cs-cs_dry/rm < 0)
            c_dry = cont & ~wet_col
        elif rule == 'parts':    # as built: the crust by its own depth, the sediment by its top on the crust's wet level
            c_dry = cont & (np.where(own_airy < 0, own_airy*rm/(rm-rw), own_airy)+cs > 0)
            wet_col = cont
        else:
            raise ValueError(f"water_load_rule {rule!r}: 'parts', 'column' or 'displaced'")
        dry = np.where(cont, rc*load+np.where(c_dry, cs_dry, 0.), np.where(above, rc*anomaly+sm_dry, 0.))
        if dense is not None and not thick_local:
            dry = dry+dense
        wet =np.where(cont, np.where(c_dry, 0., cs_wet), np.where(above, 0., (rc-rw)*anomaly+sm_wet))
        defl = self.flex_dry.deflection(dry)+self.flex_wet.deflection(wet)
        z = np.where(cont, p['cont_ref_elev_m']+load+thin*(rm-rc)/rm+cs, floor+anomaly+sh)-defl
        z = z+np.where(wet_col & (own_airy < 0), own_airy*rw/(rm-rw), 0.)
        if dense is not None and thick_local:
            z = z-np.where(cont, dense/rm, 0.)          # the densified root's own (local) depression
        return z
