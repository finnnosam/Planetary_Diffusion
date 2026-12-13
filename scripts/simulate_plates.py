"""Plate layer: simulate plates, crust and coarse erosion from a supercontinent and draw maps (docs/planet-layer-plan.md, steps 5-6).

  python -m scripts.simulate_plates                    # n = 217 (46 km), 250 Myr, seed 1
  python -m scripts.simulate_plates --seeds 1,2,3 --years 250

Writes outputs/planet-plates/<timestamp>/: index.html with maps every 25 Myr and present-day fields, stats.json
(time series and present-day statistics against Earth), and snapshots/ (world fields every --save-every Myr over the
last --save-last Myr, every 10 Myr before; plate rotations at every save).

Every entry of the stats series also carries 'trench_arrivals' (planet_reviews.crust_budget.trench_arrivals of that
step's state: arc / plateau crust and sediment carried into subduction boundaries, km^3/yr, and the node lengths),
so crust_budget does not need 1 Myr snapshots (forty-eighth pass). The landscape stage does: a run that feeds it keeps
--save-every 1 (the default here; sweeps save every 5 Myr).
"""
import argparse
import json
import os
import time
from pathlib import Path

import numpy as np

from planet_grid import fields
from planet_grid.sphere_graph import CubeSphere
from planet_tectonics.plates import PlateSim, RIDGE, SUBDUCTION, COLLISION, TRANSFORM, CONVERGENT
from planet_grid.paths import OUTPUTS

# scripts.sweep_plates sets this in its workers: called with the run's time (Myr) after every recorded step, for its
# progress line (sixty-eighth pass; output only)
PROGRESS = None

EARTH = {'land_fraction': .29, 'land_mean_elevation_m': 840., 'ocean_age_mean_myr': 64., 'ocean_age_max_myr': 180., 'ridge_km': 65000.,
         'subduction_km': 55000., 'plates_bird2003': 52, 'largest_plate_mkm2': 104.}


def boundary_lengths(g, st):
    h = np.sqrt(g.area.mean())/1e3
    bt = st['boundary_type']
    # boundary nodes appear on both sides; halve to get line length
    return {name: float((bt == code).sum()*h/2) for name, code in (('ridge_km', RIDGE), ('subduction_km', SUBDUCTION),
                                                                      ('collision_km', COLLISION), ('transform_km', TRANSFORM),
                                                                      ('convergent_no_slab_km', CONVERGENT))}


def summary(sim, st, *, plate_table=None):
    g = sim.g
    A = g.area.sum()
    land = st['elevation_m'] > 0
    oa = st['ocean_age_myr']; ok = ~np.isnan(oa)
    plate_table = sim.plate_table() if plate_table is None else plate_table
    sizes = np.sort([r['area_km2'] for r in plate_table])[::-1]/1e6
    w = g.area[ok]
    kinds = {}
    for e in sim.events:
        kinds[e['kind']] = kinds.get(e['kind'], 0)+1
    z = st['elevation_m']
    return {'time_myr': sim.t, 'plates': len(sim.plates), 'plates_over_1mkm2': int((sizes > 1).sum()),
            'plate_areas_mkm2': [round(float(s), 2) for s in sizes], 'events': kinds,
            'land_fraction': float(g.area[land].sum()/A), 'continental_fraction': float(g.area[st['continental']].sum()/A),
            'land_mean_elevation_m': float(np.average(z[land], weights=g.area[land])) if land.any() else 0.,
            'max_elevation_m': float(z.max()),  # every committed step, including dates between snapshots
            'land_elevation_percentiles_m': {str(q): float(np.percentile(z[land], q)) for q in (10, 25, 50, 75, 90, 99)} if land.any() else {},
            'sediment_max_m': float(st['sediment_m'].max()), 'erosion_totals_km3': {k: v/1e9 for k, v in sim.erosion_totals.items()},
            'continental_volume_km3': sim.continental_volume()/1e9,
            'continental_sediment_km3': sim.continental_sediment_volume()/1e9,
            'sediment_ledger_km3': {k: v/1e9 for k, v in sim.sed_ledger.items()},
            # the plate layer's own crust-volume ledger (km^3; its sum is continental_volume_km3's change): merges,
            # pieces, holes, new nodes and the raster increments, which crust_budget's terms cannot see (pass 95)
            'crust_ledger_km3': {k: v/1e9 for k, v in sim.ledger.items()},
            'ocean_age_mean_myr': float((oa[ok]*w).sum()/w.sum()), 'ocean_age_max_myr': float(oa[ok].max()),
            'speeds_cm_yr': [round(r['speed_cm_yr'], 2) for r in plate_table],
            'pinholes': sim.pinholes(), 'new_crust_nodes': int(st['new_crust'].sum()), **boundary_lengths(g, st),
            # plate pieces other than each plate's largest (B-b, thirty-seventh pass) and piece_rule 'plates' counters
            'detached_area_frac': sim.detached_area()/A, 'piece_stats': dict(getattr(sim, 'piece_stats', {})),
            # the docked arc crust's largest single-node gains (pass 139, output only)
            'dock_stats': dict(getattr(sim, 'dock_stats', {})),
            'elevation_percentiles_m': {str(q): float(np.percentile(st['elevation_m'], q)) for q in (5, 25, 50, 75, 95)},
            'sea_level_on_datum_m': float(st.get('sea_level_m', 0.)),
            'loading_sea_level_m': float(sim.loading_sea_level),
            # continental area (flag) change over the run and by mechanism, as fractions of the surface; the
            # residual is nearest-node bookkeeping (twenty-seventh pass)
            'continental_area_change_frac': float((g.area[st['continental']].sum()-getattr(sim, 'area0', np.nan))/A),
            'area_ledger_frac': {k: v/A for k, v in getattr(sim, 'area_ledger', {}).items()}}


def save_snapshot(folder, sim, st, *, plate_table=None):
    folder.mkdir(parents=True, exist_ok=True)
    if 'arc_load' in sim.world:
        # Solver history for isolated surface replays, outside the public snapshots.
        history = folder.parent/'arc_load'
        history.mkdir(exist_ok=True)
        np.savez_compressed(history/f't{sim.t:+07.1f}.npz', arc_load=sim.world['arc_load'].astype(np.float32))
    np.savez_compressed(folder/f't{sim.t:+07.1f}.npz', **{k: v for k, v in st.items() if k != 'time_myr'}, time_myr=sim.t)
    plate_table = sim.plate_table() if plate_table is None else plate_table
    (folder/f't{sim.t:+07.1f}-plates.json').write_text(json.dumps(plate_table))


# Elevation colours for the maps every 25 Myr (relative to sea level, m): blues below 0 m, a hypsometric tint above
# (green lowland, olive and sand uplands, browns, grey-brown, snow). matplotlib's 'terrain' put 0 m in the middle of
# its ramp, so shallow sea (-1500..0 m) came out green like lowland (changed 25 Oct 2026). N = 65,536 levels, as in
# planet_reviews/elevation_shading.py, so gentle plains draw no false contour bands.
MAP_STOPS_M = [(-6000, '#0b2447'), (-4500, '#13386b'), (-3000, '#1f5791'), (-1500, '#3478b3'), (-500, '#5c9fd0'),
               (-150, '#8cc3e3'), (-1, '#b8ddef'),
               (0, '#5f9654'), (150, '#7fac63'), (400, '#a9bf78'), (800, '#cfcd92'), (1300, '#c5a881'),
               (2000, '#c49c74'), (3000, '#9c765e'), (4200, '#8d827b'), (5200, '#cbc6c2'), (6000, '#f8f8f8')]


def map_colours():
    """(cmap, norm) for the elevation maps: MAP_STOPS_M over -6000..6000 m."""
    from matplotlib.colors import LinearSegmentedColormap, Normalize
    lo, hi = MAP_STOPS_M[0][0], MAP_STOPS_M[-1][0]
    cmap = LinearSegmentedColormap.from_list('planet_map', [((z-lo)/(hi-lo), c) for z, c in MAP_STOPS_M], N=65536)
    return cmap, Normalize(lo, hi)


def draw(out, maps, present, eq):
    import matplotlib
    matplotlib.use('Agg')
    import matplotlib.pyplot as plt
    cmap, norm = map_colours()
    rows = (len(maps)+1)//2
    fig, axs = plt.subplots(rows, 2, figsize=(16, 4.3*rows))
    for ax, (t, elev, bt) in zip(axs.ravel(), maps):
        ax.imshow(elev[eq], cmap=cmap, norm=norm, interpolation='nearest')
        b = bt[eq]
        for code, col in ((RIDGE, 'red'), (SUBDUCTION, 'black'), (COLLISION, 'magenta')):
            yy, xx = np.nonzero(b == code)
            ax.scatter(xx, yy, s=.15, c=col, linewidths=0)
        ax.set_title(f'{t:.0f} Myr: elevation; ridges red, trenches black, collisions magenta', fontsize=9); ax.axis('off')
    for ax in axs.ravel()[len(maps):]:
        ax.axis('off')
    fig.tight_layout(rect=(0, .7/(4.3*rows), 1, 1))
    cax = fig.add_axes([.25, .25/(4.3*rows), .5, .12/(4.3*rows)])
    cb = fig.colorbar(matplotlib.cm.ScalarMappable(norm=norm, cmap=cmap), cax=cax, orientation='horizontal')
    cb.set_ticks([-6000, -4000, -2000, -500, 0, 500, 1000, 2000, 3000, 4000, 6000])
    cb.ax.tick_params(labelsize=8); cb.set_label('elevation relative to sea level (m)', fontsize=9)
    fig.savefig(out/'maps.png', dpi=70); plt.close(fig)
    fig, axs = plt.subplots(3, 2, figsize=(16, 13.5))
    st = present
    panels = [('plate id', st['plate_id'] % 20, 'tab20', None), ('ocean-floor age (Myr)', st['ocean_age_myr'], 'viridis_r', (0, 200)),
              ('crust thickness (km)', st['crust_thickness_m']/1e3, 'magma', (5, 70)),
              ('time since last collision (Myr)', st['orogeny_age_myr'], 'cividis', (0, 1500)),
              ('ocean-floor sediment (m)', st['sediment_m'], 'YlOrBr', (0, 8000)),
              ('dynamic topography (m)', st['dynamic_topography_m'], 'RdBu_r', (-1200, 1200))]
    for ax, (title, v, cm, lim) in zip(axs.ravel(), panels):
        im = ax.imshow(v[eq].astype(float), cmap=cm, vmin=None if lim is None else lim[0], vmax=None if lim is None else lim[1])
        ax.set_title(title, fontsize=10); ax.axis('off'); fig.colorbar(im, ax=ax, shrink=.7)
    fig.tight_layout(); fig.savefig(out/'present.png', dpi=70); plt.close(fig)


def run_seed(seed, a, out):
    from planet_reviews.crust_budget import trench_arrivals
    from planet_reviews.passive_survival import PassiveRecorder, RiftRecorder
    g = CubeSphere(a.n)
    t0 = time.perf_counter()
    sim = PlateSim(g, seed=seed, t0=-a.years, params=a.params)
    if os.environ.get('PLANET_ARC_TRACE') == '1' and seed < 2000:
        from scripts.arc_trace import ArcTrace
        sim._arc_observer = ArcTrace()
    if os.environ.get('PLANET_ROOT_TRACE') == '1' and sim.p['flow_slope'] == 'column':
        from scripts.root_trace import RootTrace
        sim._flow_observer = RootTrace()
    eq = fields.equirect_nodes(g, 360)
    series, maps = [], []
    passive = PassiveRecorder(g)                      # output only (sixty-sixth pass): passive margins' survival
    rifted = RiftRecorder(g)                          # output only (sixty-seventh pass): young rifted margin's fate
    sdir = out/f'seed{seed}'
    sdir.mkdir(parents=True, exist_ok=True)

    def record(s):
        if 'arc_load' in s.world:
            load = s.world['arc_load']
            if not (np.all(load >= 0.) and np.all(load <= s.world['thick']) and
                    np.all(load[~s.world['cont']] == 0.)):
                raise ValueError(f'Invalid arc load at {s.t}')
        st = s.state()
        plate_table = s.plate_table()
        series.append(summary(s, st, plate_table=plate_table))
        series[-1]['trench_arrivals'] = trench_arrivals(st, g, s.p)   # output only (forty-eighth pass)
        passive.update(s, st)
        rifted.update(s, st, passive.last)
        if PROGRESS is not None:
            PROGRESS(float(s.t))
        late = s.t > -a.save_last-1e-6
        if (late and round(s.t) % a.save_every == 0) or round(s.t) % 10 == 0:
            save_snapshot(sdir/'snapshots', s, st, plate_table=plate_table)
        if round(s.t) % 25 == 0:
            maps.append((s.t, st['elevation_m'], st['boundary_type']))
        if round(s.t) % 10 == 0:
            r = series[-1]
            print(f"seed {seed} t={s.t:6.0f}: plates {r['plates']}, land {r['land_fraction']:.0%} (mean {r['land_mean_elevation_m']:.0f} m), ocean age mean {r['ocean_age_mean_myr']:.0f} "
                  f"max {r['ocean_age_max_myr']:.0f} Myr, ridge {r['ridge_km']:.0f} km, trench {r['subduction_km']:.0f} km, pinholes {r['pinholes']}, "
                  f"sea level {r['sea_level_on_datum_m']:+.0f} m", flush=True)
    record(sim)
    sim.run(a.years, record, 1)
    if hasattr(sim, '_arc_observer'):
        (sdir/'arc_trace.json').write_text(json.dumps(sim._arc_observer.rows, allow_nan=False))
    if hasattr(sim, '_flow_observer'):
        (sdir/'root_flow.json').write_text(json.dumps(sim._flow_observer.rows, indent=1))
    st = sim.state()
    draw(sdir, maps, st, eq)
    v = [r['continental_volume_km3'] for r in series]
    # with continental_sediment the deposits on continental crust are sediment, not crust: the volume compared with
    # earlier runs (where they were crust) and with CRUST1.0's total thickness is crust + continental sediment
    layer = sim.p['continental_sediment']
    vt = [r['continental_volume_km3']+(r['continental_sediment_km3'] if layer else 0.) for r in series]
    eff = {k: v for k, v in sim.p.items() if isinstance(v, (bool, int, float, str, list, tuple, type(None)))}
    result = {'seed': seed, 'n': a.n, 'years': a.years, 'params': a.params, 'params_effective': eff,
              'seconds': time.perf_counter()-t0, 'present': series[-1],
              'continental_volume_change': vt[-1]/vt[0]-1, 'continental_crust_volume_change': v[-1]/v[0]-1, 'max_pinholes': max(r['pinholes'] for r in series), 'earth': EARTH,
              'series': series,
              'passive_record': passive.summary(),
              'rift_record': rifted.summary(),
              # every plate event with its time (thirty-ninth pass; output only): what cuts and joins plates when
              'event_list': [{k: (float(e[k]) if isinstance(e[k], (float, np.floating)) else e[k])
                              for k in ('t', 'kind', 'plate', 'new_plate', 'merged', 'area_mkm2', 'line') if k in e}
                             for e in sim.events]}
    if hasattr(sim, 'chord_stats'):                     # rift_line 'chord' (pass 72): candidate lines drawn as a chord / bisector
        result['chord_stats'] = dict(sim.chord_stats)
    if sim.margin_budget:
        result['margin_budget'] = sim.margin_budget
    (sdir/'stats.json').write_text(json.dumps(result, indent=1, default=float))
    return result


def main(argv=None):
    p = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    p.add_argument('--n', type=int, default=217)
    p.add_argument('--seeds', default='1')
    p.add_argument('--years', type=float, default=250.)
    p.add_argument('--save-every', type=int, default=1)
    p.add_argument('--save-last', type=float, default=40.)
    p.add_argument('--out', default=None)
    p.add_argument('--allow-coarse', action='store_true', help='allow n < 96 (plumbing tests only)')
    p.add_argument('--param', action='append', default=[], metavar='KEY=VALUE',
                   help='override a planet_tectonics.plates.PARAMS entry, e.g. --param erosion_theta=16')
    a = p.parse_args(argv)
    if a.n < 96 and not a.allow_coarse:
        raise SystemExit('n < 96: the erosion parameters are for ~46 km cells (n = 217) and lose meaning on much coarser '
                         'grids; use --allow-coarse for plumbing tests only')
    from planet_tectonics.plates import PARAMS
    a.params = {}
    for kv in a.param:
        k, v = kv.split('=', 1)
        if k not in PARAMS:
            raise SystemExit(f'unknown parameter {k!r}')
        a.params[k] = type(PARAMS[k])(v) if PARAMS[k] is not None and not isinstance(PARAMS[k], bool) else (v.lower() in ('1', 'true', 'yes') if isinstance(PARAMS[k], bool) else float(v))
    out = Path(a.out) if a.out else OUTPUTS/'planet-plates'/time.strftime('%Y%m%d-%H%M%S')
    out.mkdir(parents=True, exist_ok=True)
    results = [run_seed(int(s), a, out) for s in a.seeds.split(',')]
    rows = ''.join(f"<tr><td>{r['seed']}</td><td>{r['present']['plates']} ({r['present']['plates_over_1mkm2']}), largest {r['present']['plate_areas_mkm2'][0]:.0f}</td>"
                   f"<td>{r['present']['land_fraction']:.0%}</td><td>{r['present']['land_mean_elevation_m']:.0f}</td>"
                   f"<td>{r['present']['ocean_age_mean_myr']:.0f} / {r['present']['ocean_age_max_myr']:.0f}</td>"
                   f"<td>{r['present']['ridge_km']:.0f} / {r['present']['subduction_km']:.0f}</td><td>{r['continental_volume_change']:+.1%}</td>"
                   f"<td>{r['max_pinholes']}</td><td>{r['seconds']:.0f}</td></tr>" for r in results)
    imgs = ''.join(f"<h2>Seed {r['seed']}</h2><img src='seed{r['seed']}/maps.png'><img src='seed{r['seed']}/present.png'>" for r in results)
    (out/'index.html').write_text(f"<html><body style='font-family:sans-serif'><h1>Plate layer</h1><table border=1 cellpadding=4>"
                                  f"<tr><th>seed</th><th>plates (over 1 Mkm²), largest Mkm²</th><th>land</th><th>mean land elevation (m)</th><th>ocean age mean / max (Myr)</th><th>ridge / trench (km)</th>"
                                  f"<th>continental volume change</th><th>max pinholes</th><th>seconds</th></tr>{rows}"
                                  f"<tr><td>Earth</td><td>52 (Bird 2003), largest 104</td><td>29%</td><td>~840</td><td>~64 / ~180</td><td>~65,000 / ~55,000</td><td>-</td><td>-</td><td>-</td></tr>"
                                  f"</table>{imgs}</body></html>")
    print(f'written {out}')


if __name__ == '__main__':
    main()
