"""Replay present-day surfaces on fixed development columns, with no plate or erosion feedback.

  python -m scripts.preview_surface PATH_TO_ARM --arm water_load_rule=column
  python -m scripts.preview_surface PATH_TO_ARM --arm crust_density_rule=uniform
  python -m scripts.preview_surface PATH_TO_ARM --erode --arm marine_diffusion=none

Loads the seed's actual parameters. A changed law sees the same columns and loading sea
as the reconstructed control. With --erode both cases take one erosion step before reading
the final surface. Plate motion, mantle forcing and other processes remain fixed.
"""
import argparse
import json
import os
from concurrent.futures import ProcessPoolExecutor
from pathlib import Path
from time import perf_counter

import numpy as np

from planet_grid.sphere_flexure import SphereFlexure
from planet_grid.sphere_graph import CubeSphere
from planet_reviews.crust_review import run_params
from planet_reviews.geography import Geo
from planet_tectonics.surface import SurfaceMixin
from scripts.preview_plates import DEVELOPMENT, WARNING, comparison, measure, output_folder, overrides, run_group

SURFACE_KEYS = {'water_load_rule', 'thermal_water_rule', 'mantle_water_rule', 'crust_density_rule', 'rho_lower_crust',
                'lower_crust_share', 'densify_start_gpa', 'densify_neutral_gpa', 'thinning_local_isostasy',
                'thickening_local_isostasy', 'te_m', 'cont_ref_elev_m', 'cont_ref_thick_m', 'water_volume_km3'}
EROSION_KEYS = {'erosion_K_factor', 'erosion_Kd_factor', 'erosion_Sc', 'erosion_theta', 'marine_diffusion',
                'shelf_kappa_m2_yr', 'cliff_retreat_m_yr', 'shelf_wave_base_m', 'margin_wedge',
                'stable_erodibility', 'orogen_erodibility_tau_myr', 'lake_fill_rule'}


class FrozenSurface(SurfaceMixin):
    def __init__(self, g, snap, params):
        self.g, self.p = g, params
        self.t = float(snap['time_myr'])
        field = 'dynamic_topography_air_m' if self._continuous_mantle() else 'dynamic_topography_m'
        self.dyn = snap[field].astype(float)
        self.world = dict(cont=snap['continental'], thick=snap['crust_thickness_m'].astype(float),
                          sed=snap['sediment_m'].astype(float), therm=self.t-snap['lithosphere_age_myr'].astype(float),
                          born=self.t-snap['ocean_age_myr'].astype(float))
        if params.get('arc_load_rule') == 'carry':
            self.world['arc_load'] = snap['arc_load'].astype(float)
        kw = dict(rho_load=1., nthreads=2, limit_modes=params['water_load_rule'] == 'displaced')
        rm, rw, te = params['rho_mantle'], params['rho_water'], params['te_m']
        self.flex_dry = SphereFlexure.for_graph(g, te, rho_mantle=rm, **kw)
        self.flex_wet = SphereFlexure.for_graph(g, te, rho_mantle=rm-rw, **kw)

    def baseline(self, snap, loading):
        target = float(snap['sea_level_m'])
        if loading is None:
            if self.p['water_load_rule'] != 'displaced' or self.p['water_volume_km3'] is None:
                raise ValueError('Missing loading sea on an unsupported legacy run')
            # Earlier displaced runs lack the input level. Solve the scalar water-volume
            # equation by secant iterations, then verify the map independently below.
            self.sea_level = target+1.
            prior, f0 = self.sea_level, self.surface()[2]-target
            loading = target
            for _ in range(6):
                self.sea_level = loading
                f = self.surface()[2]-target
                if abs(f) < 1e-5:
                    break
                if abs(f-f0) < 1e-10:
                    raise ValueError('Cannot recover the loading sea from this snapshot')
                prior, f0, loading = loading, f, loading-f*(loading-prior)/(f-f0)
            else:
                raise ValueError('Loading sea did not converge')
        self.sea_level = loading
        z = self.surface()[0]
        error = np.abs(z-snap['elevation_m'])
        p95, peak = np.percentile(error, 95), error.max()
        if not (p95 <= 1. and peak <= 5.):
            raise ValueError(f'Cannot reproduce stored map: p95 {p95:.4f} m, max {peak:.4f} m')
        return z, float(p95), float(peak)

    def eroded(self, snap):
        """Isolate one coarse erosion step, including the response to its redistributed load."""
        self.h_min, self.bound = self.g.spacing_min(), self.g.diffusion_bound()
        self.btype = snap['boundary_type']
        self.world['orog'] = self.t-snap['orogeny_age_myr'].astype(float)
        if self.p['sediment_rock'] == 'burial':
            self.world['rock'] = snap['sediment_rock_m'].astype(float)
        self.erosion_totals = dict(continental_eroded_m3=0., continental_deposited_m3=0., ocean_sediment_m3=0.)
        dt, ds = self._erode(self.world['thick'])
        if 'arc_load' in self.world:
            self.world['arc_load'] = np.maximum(0., self.world['arc_load']+np.minimum(dt, 0.))
        thick = self.world['thick']+dt
        return dict(snap, elevation_m=self.elevation(thick, self.world['sed']+ds), crust_thickness_m=thick)


def replay(seed, folder, changes, erode):
    start = perf_counter()
    path = folder/f'seed{seed}'
    stats = json.loads((path/'stats.json').read_text())
    p = run_params(path)
    if stats['seed'] != seed or stats['n'] != 217 or stats['present']['time_myr'] != 0:
        raise ValueError(f'Expected a completed n=217 run for seed {seed}')
    with np.load(path/'snapshots'/'t+0000.0.npz') as data:
        keys = ['time_myr', 'sea_level_m', 'continental', 'crust_thickness_m', 'sediment_m',
                'dynamic_topography_m', 'lithosphere_age_myr', 'ocean_age_myr', 'elevation_m']
        if 'dynamic_topography_air_m' in data:
            keys.append('dynamic_topography_air_m')
        if erode:
            keys.extend(['orogeny_age_myr', 'boundary_type'])
            if p['sediment_rock'] == 'burial':
                keys.append('sediment_rock_m')
        snap = {k: data[k] for k in keys}
    if p.get('arc_load_rule') == 'carry':
        with np.load(path/'arc_load'/'t+0000.0.npz') as history:
            snap['arc_load'] = history['arc_load']
    g = CubeSphere(217)
    geo = Geo(g)
    control = FrozenSurface(g, snap, p)
    loading = stats['present'].get('loading_sea_level_m')
    base, p95, peak = control.baseline(snap, loading)
    values = []
    for change in changes:
        if control._continuous_mantle() and change.get('mantle_water_rule') == 'lagged':
            raise ValueError('Cannot infer the previous erosion mask from a continuous run')
        trial = FrozenSurface(g, snap, {**p, **change})
        trial.sea_level = control.sea_level
        result = trial.eroded(snap) if erode else dict(snap, elevation_m=trial.elevation())
        values.append(measure(geo, result))
    level = control.sea_level
    baseline = measure(geo, control.eroded(snap) if erode else dict(snap, elevation_m=base))
    return dict(seed=seed, seconds=perf_counter()-start, loading_m=level,
                inferred=loading is None, p95_m=p95, max_m=peak, mean=baseline, trials=values)


def main(argv=None):
    parser = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    parser.add_argument('folder', type=Path)
    parser.add_argument('--arm', action='append', required=True)
    parser.add_argument('--erode', action='store_true')
    a = parser.parse_args(argv)
    try:
        changes = [overrides(spec) for spec in a.arm]
    except (ValueError, KeyError) as exc:
        parser.error(str(exc))
    allowed = SURFACE_KEYS | EROSION_KEYS if a.erode else SURFACE_KEYS
    for change in changes:
        if not set(change) <= allowed:
            parser.error('Supported keys: '+', '.join(sorted(allowed)))
    os.environ['NUMBA_NUM_THREADS'] = '2'
    start = perf_counter()
    print(WARNING, 'Fixed plates at 0 Myr.', 'One erosion step.' if a.erode else 'Fixed columns.', flush=True)
    with ProcessPoolExecutor(max_workers=6) as pool:
        rows = run_group(pool, replay, DEVELOPMENT, a.folder, changes, a.erode)
    print('Seed order:', *DEVELOPMENT)
    print('Reconstructed baseline maximum errors (m):', *(f"{r['max_m']:.4f}" for r in rows))
    print('Loading levels inferred:', sum(r['inferred'] for r in rows))
    for i, change in enumerate(changes):
        print(change)
        print(comparison(rows, [dict(seed=r['seed'], mean=r['trials'][i]) for r in rows]))
    elapsed = perf_counter()-start
    out = output_folder()
    report = dict(warning=WARNING, source=str(a.folder.resolve()), erode=a.erode, arms=changes,
                  seconds=elapsed, rows=rows)
    (out/'surface.json').write_text(json.dumps(report, indent=2, allow_nan=False))
    print(f'Elapsed {elapsed:.1f}s. Results in {out}')


if __name__ == '__main__':
    main()
