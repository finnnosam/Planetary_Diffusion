"""Compare one unperturbed historical trajectory with reconstructed Earth."""
import argparse
from datetime import datetime
import json
from pathlib import Path
import shutil

import numpy as np

from planet_grid.fields import equirect_nodes, nearest_nodes
from planet_grid.paths import OUTPUTS
from planet_grid.sphere_graph import CubeSphere
from planet_reviews.atlas_terrain import grid, reduce_grid, terrain
from planet_reviews.geography import marine_surface
from scripts.earth_drift import AGES, earth_stages, model_stage, points
from scripts.earth_frame import add_frame_flag, atlas_path, directions
from scripts.earth_history import COLORS, code, encode, model_maps, projection, read_earth, statistics, viewer
from scripts.earth_mantle import add_prior_flags
from scripts.historical_start import historical, prepare
from scripts.earth_relief import add_coast_flag, coast_label, infer, install, save
from scripts.origin_report import motion_summary
from scripts.plate_origins import monitor, record
from scripts.preview_plates import overrides


def parameters(spec):
    changes = overrides(spec)
    for k in changes:
        if k == 'water_volume_km3':
            raise ValueError('Earth Start uses the reference water inventory')
        if k.startswith('start_'):
            raise ValueError(f'{k} is replaced by the historical initialization')
    return changes


def land_errors(earth, model, area):
    """Percentage of the whole measured area on the wrong side of sea level."""
    ref, dry = earth > 0, model > 0
    pct = 100./area.sum()
    missed = area[ref & ~dry].sum()*pct
    extra = area[dry & ~ref].sum()*pct
    return dict(missed_pct=missed, extra_pct=extra, disagreement_pct=missed+extra)


def comparison(earth, model):
    """Measure both surfaces at their own sea levels, including geographic overlap."""
    result = {}
    for k in (1, 3):
        a, b = (reduce_grid(z, k) if k > 1 else z for z in (earth, model))
        if a.shape != b.shape:
            raise ValueError('Expected co-registered maps')
        g = grid(len(a))
        row = result[str(k)] = dict(Earth={}, model={}, land_errors={})
        for mode in ('raw', 'marine'):
            if mode == 'marine':
                a, b = (marine_surface(z.ravel(), g)[0].reshape(z.shape) for z in (a, b))
            row['Earth'][mode] = terrain(a)
            row['model'][mode] = terrain(b)
            row['land_errors'][mode] = land_errors(a.ravel(), b.ravel(), g.area)
    return result


def start_warnings(initial, fit):
    """Keep initialization biases visible even for an arm changing surface physics."""
    ref, model = (initial[k]['raw'] for k in ('Earth', 'model'))
    checks = {
        'median height': abs(model['median_m']-ref['median_m']) <= 100,
        'land area': abs(model['land_pct']-ref['land_pct']) <= 3,
        'high land': abs(model['above_1km_pct_land']-ref['above_1km_pct_land']) <= 3,
        'local relief': .5*ref['dry_step_m'] <= model['dry_step_m'] <= 2*ref['dry_step_m'],
        'enclosed water': model['enclosed'] < 45,
        'small islands': model['small_pct_land'] < 1,
        'crust volume': abs(fit['volume_change_pct']) <= 15,
    }
    return [name for name, ok in checks.items() if not ok]


def poster(out, earth, model, row, conditioned=False, coast_fit=None, frame=None):
    import matplotlib
    matplotlib.use('Agg')
    import matplotlib.pyplot as plt

    ink, paper = '#17344b', '#f7f5ee'
    mask, i, j = projection(425)
    palette = matplotlib.colors.to_rgba_array(COLORS)
    fig = plt.figure(figsize=(13, 7.4), facecolor=paper)

    def label(x, y, s, size=11, bold=False, align='left'):
        fig.text(x, y, s, color=ink, size=size, weight='bold' if bold else 'normal', ha=align)

    label(.04, .935, 'Land at 250 Ma', 21, True)
    label(.96, .935, 'Equal-area maps   /   1° cells   /   Elevation above each sea', align='right')
    names = ['Reconstructed Earth', 'Earth Start']
    for col, (z, name, key) in enumerate(zip((earth, model), names, ('Earth', 'model'))):
        x = .265+.47*col
        label(x, .871, name, 14, True, 'center')
        ax = fig.add_axes([x-.225, .457, .45, .395])
        ax.axis('off')
        image = np.zeros((*mask.shape, 4))
        image[mask] = palette[code(z[i, j])]
        ax.imshow(image, interpolation='nearest')
        r = row[key]['raw']
        label(x, .42, f"{r['land_pct']:.1f}% land    /    Median {r['median_m']:,.0f} m    /    "
              f"{r['enclosed']} enclosed water bodies", 11, True, 'center')
    labels = ['0–200 m', '200–500 m', '0.5–1 km', '1–2 km', '2–4 km', '>4 km']
    label(.04, .342, 'Share of dry land in each elevation band', 14, True)
    err = row['land_errors']['raw']
    label(.96, .342, f"Missed land {err['missed_pct']:.2f}%   /   Extra land {err['extra_pct']:.2f}% of globe",
          align='right')
    for col, (band, color) in enumerate(zip(labels, COLORS[4:], strict=True)):
        x = .227+.124*col
        fig.add_artist(plt.Rectangle((x, .273), .111, .04, color=color, transform=fig.transFigure))
        label(x+.0555, .242, band, 10, False, 'center')
        for n, key in enumerate(('Earth', 'model')):
            pct = row[key]['raw']['bands_pct_land'][col]
            label(x+.0555, .185-.05*n, '<0.1%' if 0 < pct < .05 else f'{pct:.1f}%', 12, True, 'center')
    for n, name in enumerate(names):
        label(.04, .185-.05*n, name, 11)
    source = ('PALEOMAP at 250 Ma informs the initial crust. Later maps are independent checks.'
              if conditioned else 'The simulator generates heights independently.')
    if coast_fit:
        source = f"{coast_label(coast_fit)} replace {coast_fit['discarded_ocean_pct']:.2f}% of dated ocean with continent."
    if frame:
        source = f"Initial ranks use {frame['method']} registration. Earth is shown in its original frame."
    label(.04, .07, 'Enclosed water excludes the largest connected ocean. '+source, 10)
    label(.04, .033, 'Scotese & Wright (2018) PALEOMAP, regridded and coloured under CC BY 4.0    /    '
          'Initial plates and ocean ages from Müller et al. (2019)', 10)
    fig.savefig(out/'start.png', dpi=125)
    plt.close(fig)


def report(out, arm, index, first=None):
    info = json.loads(((arm/'seed0/history.json') if first is None else (out/'initial.json')).read_text())
    conditioned = 'relief' in info
    ages = AGES if first is None else [250]
    earth = np.stack([read_earth(age) for age in ages])
    model = model_maps(arm, 0, index) if first is None else [reduce_grid(first[index], 4)]
    rows = [dict(age=age, **comparison(a, b)) for age, a, b in zip(ages, earth, model, strict=True)]
    initial = rows[0]['1']
    frame = info.get('relief', {}).get('frame')
    if frame:
        print('Initial rank registration', frame['method'], 'Atlas comparisons use original coordinates.')
    print('Wet/dry disagreement at 250 Ma', initial['land_errors'])
    poster(out, earth[0], model[0], initial, conditioned, info.get('coast_fit'), frame)
    data = dict(frames=rows, relief=info.get('relief'), coast_fit=info.get('coast_fit'), changes=info.get('changes', {}),
                inherited_slabs=info.get('inherited_slabs', False), slabs_only=info.get('slabs_only', False),
                mean_start=info.get('mean_start', False))
    if data['mean_start']:
        print('Diagnostic with the initial random mantle field omitted. Later draws are unchanged.')
    if data['slabs_only']:
        print('Diagnostic with reduced mantle power. The unrelated background field is omitted.')
    if conditioned:
        data['start_warnings'] = start_warnings(initial, info['relief'])
        print('Initial terrain warnings', data['start_warnings'])
    for name in ('Earth', 'model'):
        r = initial[name]['raw']
        print(f"{name} at 250 Ma   median {r['median_m']:.0f} m   above 1 km {r['above_1km_pct_land']:.1f}%"
              f"   small islands {r['small_islands']}   enclosed water bodies {r['enclosed']}")
    if first is None:
        if info['perturbation'] != 0 or [r['t'] for r in info['series']] != list(range(-250, 1)):
            raise ValueError('Expected an unperturbed, complete Earth start')
        data.update(source=str(arm.resolve()),
                    peak_m=max(r['peak'] for r in info['series']),
                    min_crust_m=min(r['minimum'] for r in info['series']))
        if data['peak_m'] > 8850 or data['min_crust_m'] <= 0:
            print('Integrity warning', data['peak_m'], data['min_crust_m'])
        xyz = points(2400)
        idx = nearest_nodes(CubeSphere(217), xyz)
        motion = dict(Earth=list(earth_stages(xyz)),
                      model=[dict(age=t, **model_stage(arm, 0, t, xyz, idx)) for t in range(250, 0, -10)])
        stats, grids, profiles = {}, {}, {}
        for name, maps in [('Earth', earth), ('model', model)]:
            grids[name] = [encode(z) for z in maps]
            stats[name] = {str(k): statistics(maps if k == 1 else reduce_grid(maps, k)) for k in (1, 3)}
            profiles[name] = [row['1'][name]['raw'] for row in rows]
            data[name] = dict(motion=motion_summary(motion[name]), stages=motion[name], turnover=stats[name])
            print(name, 'mean motion (km per 10 Myr)', round(data[name]['motion']['motion'], 1))
        label = 'Earth Start'
        if frame:
            label += ' · '+frame['method']+' registration'
        if data['mean_start']:
            label += ' · Mean initial background'
        if info.get('coast_fit'):
            label += ' · '+coast_label(info['coast_fit'])
        viewer(out, motion, stats, grids, {'Earth': 'Reconstructed Earth', 'model': label},
               'model', {'Central': ['model']}, profiles=profiles, conditioned=conditioned)
    (out/'terrain.json').write_text(json.dumps(data, indent=2, allow_nan=False))


def main(argv=None):
    parser = argparse.ArgumentParser(description=__doc__)
    mode = parser.add_mutually_exclusive_group()
    mode.add_argument('--initial-only', action='store_true', help='Solve and compare the first frame only')
    mode.add_argument('--replay', action='store_true', help='Pair free and prescribed rotations from 250 to 240 Ma')
    mode.add_argument('--from-run', type=Path, help='Report an existing Earth Start or Plate Origins folder')
    parser.add_argument('--independent', action='store_true', help='Use the original start without PALEOMAP heights')
    add_coast_flag(parser)
    add_frame_flag(parser)
    add_prior_flags(parser)
    parser.add_argument('--out', type=Path, help='New output directory')
    parser.add_argument('--arm', type=parameters, help='Comma-separated parameter changes, e.g. water_load_rule=column')
    args = parser.parse_args(argv)
    prior = args.slabs or args.slabs_only or args.slabs_mean_start
    if args.relief_frame:
        if args.from_run or args.independent or args.reconcile_coasts:
            parser.error('Relief registration needs a fresh conditioned start with the original crust mask')
        try:
            atlas_path(args.relief_frame)
        except FileNotFoundError as exc:
            parser.error(str(exc))
    if args.reconcile_coasts and (args.from_run or args.independent):
        parser.error('Coastline reconciliation requires a fresh conditioned start')
    if prior and (args.from_run or args.independent):
        parser.error('Use a slab record on a fresh conditioned start')
    if args.independent and (args.from_run or args.replay):
        parser.error('The independent start is available on fresh free runs only')
    if args.from_run and args.arm:
        parser.error('Cannot change parameters when reporting saved maps')
    out = args.out or OUTPUTS/datetime.now().strftime('earth-start-%Y%m%d-%H%M%S-%f')
    out.mkdir(parents=True, exist_ok=False)
    print(out, flush=True)
    arm = (args.from_run or out)/'historical'
    first = None
    if not args.from_run:
        kwargs = {}
        if prior:
            kwargs['slabs'] = shutil.copyfile(prior, out/'slabs.npz')
            kwargs['slabs_only'] = args.slabs_only is not None
            kwargs['mean_start'] = args.slabs_mean_start is not None
        reference = None if args.independent else read_earth(250)
        coast_fit = prepare(out/'initial.npz', coast_reference=reference if args.reconcile_coasts else None,
                            coast_method=args.reconcile_coasts or 'full')
        # Infer once on reference physics. An experimental arm must never
        # adjust the starting thickness to hide its own surface response.
        sim, meta = historical(out/'initial.npz', 0, args.arm if args.independent else None, **kwargs)
        if not args.independent:
            if args.relief_frame:
                xyz, frame = directions(sim.g, sim.world['cont'], args.relief_frame)
                thick, fit = infer(sim, reference, spatial=True, reference_xyz=xyz)
                fit['frame'] = frame
            else:
                thick, fit = infer(sim, reference, spatial=True)
            if args.arm:
                del sim
                sim, meta = historical(out/'initial.npz', 0, args.arm, **kwargs)
            install(sim, thick, fit['sea_m'])
            meta['relief'] = fit
            if coast_fit is not None:
                meta['coast_fit'] = coast_fit
            save(out, thick, fit)
        meta.update(changes=args.arm or {}, params_effective=sim.p.copy())
        (out/'initial.json').write_text(json.dumps(dict(**meta, **monitor(sim, sim.state())), indent=2))
        if args.initial_only or args.replay:
            first = sim.state()['elevation_m']
        else:
            record(sim, arm, 0, meta, progress=True)
        del sim
    report(out, arm, equirect_nodes(CubeSphere(217), 720), first)
    if args.replay:
        from scripts.earth_replay import replay
        replay(out, args.arm)


if __name__ == '__main__':
    main()
