"""PlateSim, start: the supercontinent and its plates, start poles."""
import numpy as np

from planet_grid import fields
from planet_landscape import graph_landscape as gl

from planet_tectonics.crust_kernels import quantile_map
from planet_tectonics.lithosphere import elevation_term, start_ages, start_ages_crust
from planet_tectonics.graphops import components, nearest_label
from planet_tectonics.isostasy import _solid_thickness, loose_cap
from planet_tectonics.params import (EARTH_STABLE_CRUST_KM, EARTH_STABLE_CRUST_Q, EARTH_STABLE_SED_BULK_M,
                                     EARTH_STABLE_SED_BARE, EARTH_STABLE_SED_FIELD, EARTH_STABLE_SED_RHO, RIDGE)
from planet_tectonics.plate import Plate


def _nscore(x, w):
    """Normal scores of x by area-weighted mid-rank (ties broken by order)."""
    from statistics import NormalDist
    o = np.argsort(x, kind='stable'); cw = np.cumsum(w[o]); u = np.empty(x.size)
    u[o] = (cw-.5*w[o])/cw[-1]
    inv = NormalDist().inv_cdf
    return np.array([inv(v) for v in np.clip(u, 1e-6, 1-1e-6)])


def _wcorr(x, y, w):
    return float(np.sum(w*x*y)/np.sqrt(np.sum(w*x*x)*np.sum(w*y*y)))


def start_sediment(crust, area, xyz, cont, rng, p, bare=None):
    """start_sediment: solid sediment thickness (m) on the start's continental nodes (crust, area: theirs; xyz, cont:
    the whole graph's). Earth's stable cover (EARTH_STABLE_SED_BULK_M) by area-weighted rank of a Gaussian copula,
    rho z(crust) + sqrt(1 - rho^2) z(field), with Earth's rho and Earth's spatial correlation (PARAMS text).
    With bare (start_cover 'accommodation': the bare level of the same nodes), b1 z(crust) + b2 z(bare) +
    sqrt(1 - R^2) z(field): the regression weights that give the score Earth's correlations with the crust and the
    bare level (EARTH_STABLE_SED_BARE) under the start's own correlation between them; R^2 = b . r (capped at 0.99)."""
    lmax, slope = EARTH_STABLE_SED_FIELD
    f = fields.random_field(xyz, lmax, slope, rng)[cont]
    if bare is None:
        rho = EARTH_STABLE_SED_RHO
        z = rho*_nscore(crust, area)+np.sqrt(1.-rho**2)*_nscore(f, area)
    else:
        x1, x2 = _nscore(crust, area), _nscore(bare, area)
        r12 = _wcorr(x1, x2, area)
        s1, s2 = EARTH_STABLE_SED_BARE
        b1, b2 = (s1-r12*s2)/(1.-r12**2), (s2-r12*s1)/(1.-r12**2)
        R2 = b1*s1+b2*s2
        if R2 > .99:
            b1, b2, R2 = b1*np.sqrt(.99/R2), b2*np.sqrt(.99/R2), .99
        z = b1*x1+b2*x2+np.sqrt(1.-R2)*_nscore(f, area)
    bulk = quantile_map(z, area, q=EARTH_STABLE_CRUST_Q, target=EARTH_STABLE_SED_BULK_M)
    if not p['sediment_compaction']:
        return bulk
    return np.maximum(_solid_thickness(bulk, p['phi0_continent'], p['compaction_c_continent_per_km']), 0.)


class StartMixin:
    """PlateSim, start: the supercontinent and its plates, start poles."""

    # ------------------------------------------------------------------ start
    def _new_plate(self, axis, speed):
        pl = Plate(self.next_id, self.g.size, axis, speed)
        self.next_id += 1
        self.plates.append(pl)
        return pl


    def _init_supercontinent(self, n_plates, n_cont_plates, frac):
        g, rng, p = self.g, self.rng, self.p
        xyz = g.xyz
        s = rng.normal(size=3); s /= np.linalg.norm(s)
        self.sc_centre = s
        ang = np.arccos(np.clip(xyz@s, -1, 1))
        score = ang+.35*fields.random_field(xyz, 12, 2.5, rng)
        cont = score <= np.quantile(score, frac)
        lab = components(cont, g.nbr)
        sizes = np.bincount(lab[lab >= 0], weights=g.area[lab >= 0])
        cont = lab == np.argmax(sizes)
        ocean_lab = components(~cont, g.nbr)            # fill small enclosed seas
        osz = np.bincount(ocean_lab[ocean_lab >= 0], weights=g.area[ocean_lab >= 0])
        small = np.flatnonzero(osz < .02*g.area.sum())
        cont |= np.isin(ocean_lab, small)

        # cratons (Voronoi cells inside the continent) welded by old orogens
        cids = np.flatnonzero(cont)
        n_cr = int(rng.integers(7, 12))
        seeds = np.full(g.size, -1, np.int64)
        seeds[rng.choice(cids, n_cr, replace=False)] = np.arange(n_cr)
        clab, _ = nearest_label(np.where(cont, seeds, -2), g.nbr, np.where(cont[g.nbr] & cont[:, None], g.dist, 1e30))
        boundary = self._label_boundary(cont, clab)
        d_suture = gl.distance_to(boundary, g.nbr, g.dist)
        d_coast = gl.distance_to(~cont, g.nbr, g.dist)
        craton_age = rng.uniform(1500, 3500, n_cr)
        pair_age = rng.uniform(300, 1500, (n_cr, n_cr)); pair_age = np.triu(pair_age)+np.triu(pair_age, 1).T
        thick = (p['cont_ref_thick_m']-500.+1500.*fields.random_field(xyz, 24, 2., rng)
                 + 4000.*np.exp(-d_suture/150e3)+2000.*np.clip((d_suture-300e3)/300e3, 0, 1))
        if p['start_crust'] == 'earth':                 # Earth's stable crust distribution, the field's order kept
            thick[cont] = quantile_map(thick[cont], g.area[cont], target=tuple(1e3*k for k in EARTH_STABLE_CRUST_KM))
        elif p['start_crust'] != 'assumed':
            raise ValueError(f"start_crust {p['start_crust']!r}: 'assumed' or 'earth'")
        rule = p['start_sediment']
        if rule not in ('none', 'continent', 'all'):
            raise ValueError(f"start_sediment {rule!r}: 'none', 'continent' or 'all'")
        if p['start_cover'] not in ('copula', 'accommodation'):
            raise ValueError(f"start_cover {p['start_cover']!r}: 'copula' or 'accommodation'")
        sed0 = np.zeros(g.size)
        if rule != 'none':                               # Earth's stable cover, joined to the crust before the rim
            sed0[cont] = start_sediment(thick[cont], g.area[cont], xyz, cont, np.random.default_rng([self.seed, 9]), p)
        thick_stable = thick                             # the crust before the rim (start_cover 'accommodation')
        thick = thick-(p['cont_ref_thick_m']-28000.)*np.clip(1-d_coast/200e3, 0, 1)   # thinned rim at the margins
        born_c = self.t-craton_age[np.clip(clab, 0, None)]
        # old orogen age: from the two cratons it welds (nearest other-craton label across the suture)
        other = self._other_label(cont, clab)
        orog_c = np.where(d_suture < 250e3, self.t-pair_age[np.clip(clab, 0, None), np.clip(other, 0, None)], np.nan)
        # C: tectonothermal ages joined to Earth's continent by distance from the continent's edge, within a distance
        # bin by the craton's own age rank (lithosphere.start_ages; no random draw, so the run is unchanged with
        # lithosphere 'none')
        therm_c = np.full(g.size, np.nan)
        v_cr = (craton_age[np.clip(clab, 0, None)][cont]-1500.)/2000.
        if p['start_lithosphere'] == 'distance':
            therm_c[cont] = self.t-start_ages(d_coast[cont], v_cr)
        elif p['start_lithosphere'] == 'crust':           # joined to the start's own crust (journal 105)
            therm_c[cont] = self.t-start_ages_crust(d_coast[cont], thick[cont], g.area[cont], v_cr)
        else:
            raise ValueError(f"start_lithosphere {p['start_lithosphere']!r}: 'distance' or 'crust'")
        if p['start_cover'] == 'accommodation' and rule != 'none':   # the cover where its column has room (journal 129;
            # a bare start, start_sediment 'none', has no cover to place: start_cover is moot there, journal 130)
            bare = (p['cont_ref_elev_m']+(thick_stable-p['cont_ref_thick_m'])*(1.-p['rho_crust']/p['rho_mantle'])
                    + np.asarray(self.dyn, float))
            if p['lithosphere'] == 'thermal_age':
                bare = bare+elevation_term(self.t-therm_c, p)
            sed0[cont] = start_sediment(thick_stable[cont], g.area[cont], xyz, cont,
                                        np.random.default_rng([self.seed, 9]), p, bare=bare[cont])

        # plates: Voronoi with wiggled distances; n_cont_plates seeds inside the continent
        oids = np.flatnonzero(~cont)
        pseeds = np.concatenate([rng.choice(cids, n_cont_plates, replace=False), rng.choice(oids, n_plates-n_cont_plates, replace=False)])
        lab0 = np.full(g.size, -1, np.int64); lab0[pseeds] = np.arange(n_plates)
        wig = 1+.35*fields.random_field(xyz, 10, 2., rng)
        w = np.clip(.5*(wig[:, None]+wig[np.clip(g.nbr, 0, None)]), .3, None)
        if p['start_plates'] == 'voronoi':
            plab, _ = nearest_label(lab0, g.nbr, g.dist*w)
        elif p['start_plates'] == 'coast':
            nbc = np.clip(g.nbr, 0, None)
            same = (g.nbr >= 0) & (cont[nbc] == cont[:, None])
            dw = np.where(same, g.dist*w, np.inf)
            plab, _ = nearest_label(lab0, g.nbr, dw)
            while (plab < 0).any():                      # a domain component without a seed: its own plate
                un = plab < 0
                comp = components(un, g.nbr)
                first = comp == comp[np.flatnonzero(un)[0]]
                dc = gl.distance_to(~first, g.nbr, g.dist)
                lab0[int(np.argmax(np.where(first, dc, -1)))] = n_plates
                n_plates += 1
                plab, _ = nearest_label(lab0, g.nbr, dw)
        else:
            raise ValueError(f"start_plates {p['start_plates']!r}: 'voronoi' or 'coast'")
        whole = p['start_breakup'] == 'whole'           # the supercontinent's plates as one plate (see PARAMS)
        if whole:
            plab = np.where(cont | ((plab >= 0) & (plab < n_cont_plates)), 0, plab)   # all of it: no slivers on oceanic plates
        elif p['start_breakup'] != 'dispersal':
            raise ValueError(f"start_breakup {p['start_breakup']!r}: 'dispersal' or 'whole'")

        # ocean ages: distance from initial ridges (ocean-ocean plate boundaries), half rate 3 cm/yr, cap 180 Myr
        ridge = (~cont) & self._label_boundary(~cont, plab)
        d_ridge = gl.distance_to(ridge, g.nbr, g.dist)
        age_o = np.clip(d_ridge/30e3*(1+.2*fields.random_field(xyz, 16, 2., rng)), 0, 180)
        if rule == 'all':                                # the floor's pelagic rain over its own age
            sed0[~cont] = p['pelagic_m_myr']*age_o[~cont]
        rock0 = np.zeros(g.size)
        if p['sediment_rock'] == 'burial':           # Earth's stable cover is rock; elsewhere what lies below the cap
            rock0 = np.where(cont, sed0, np.maximum(sed0-loose_cap(cont, p), 0.))
        elif p['sediment_rock'] != 'none':
            raise ValueError(f"sediment_rock {p['sediment_rock']!r}: 'none' or 'burial'")

        for k in range(n_plates):
            own = plab == k
            if whole and 0 < k < n_cont_plates:          # merged into plate 0: draw its numbers, make no plate
                rng.normal(size=3); rng.uniform(2., 4.)
                continue
            c = (g.area[own, None]*xyz[own]).sum(0); c /= np.linalg.norm(c)
            if k < n_cont_plates:
                nrm = rng.normal(size=3)
                axis = nrm if whole else np.cross(s, c)+.3*nrm*np.linalg.norm(np.cross(s, c))
                speed = rng.uniform(2., 4.)
            else:
                axis = rng.normal(size=3)
                speed = rng.uniform(3., 7.)
            pl = self._new_plate(axis, speed)
            pl.mask[:] = own
            pl.cont[:] = own & cont
            pl.thick[:] = np.where(cont, thick, p['ocean_thick_m'])
            pl.born[:] = np.where(cont, born_c, self.t-age_o)
            pl.orog[:] = np.where(cont, orog_c, np.nan)
            pl.therm[:] = np.where(cont, therm_c, np.nan)
            pl.sed[:] = sed0
            pl.rock[:] = rock0
            pl.cold[:] = 0.


    def _start_poles_from_forces(self):
        """start_poles 'forces': oceanic start plates move as the force law sets them on the start's geometry, with
        coast nodes on the ocean side as trench and ocean-ocean boundary nodes as ridge."""
        g = self.g
        nb = g.nbr; ok = nb >= 0; nbc = np.where(ok, nb, 0)
        c = self.world['cont']
        other = ok & (self.owner[nbc] != self.owner[:, None])
        trench = (~c) & np.any(other & c[nbc], 1)
        ridge = (~c) & np.any(other & ~c[nbc], 1) & ~trench
        self.trench, self.btype = trench, np.where(ridge, RIDGE, 0).astype(np.int8)
        Lb = self._boundary_lengths()
        for pl in self.plates:
            own = self.owner == pl.id
            if own.any() and not (own & c).any():
                pl.speed, pl.axis = self._driving(own, pl.speed, pl.axis, relax=1.,
                                                  lengths=None if Lb is None else Lb[pl.id])
        del self.trench, self.btype                      # typed by motion from the first step on
