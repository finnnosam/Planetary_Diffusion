"""Compare one unperturbed historical trajectory with reconstructed Earth."""
import argparse
from datetime import datetime
import json
from pathlib import Path

import numpy as np

from planet_grid.fields import equirect_nodes, nearest_nodes
from planet_grid.paths import OUTPUTS
from planet_grid.sphere_graph import CubeSphere
from planet_reviews.atlas_terrain import readings, reduce_grid, shoreline, terrain
from scripts.earth_drift import AGES, earth_stages, model_stage, points
from scripts.earth_history import COLORS, code, encode, model_maps, projection, read_earth, statistics, viewer
from scripts.historical_start import historical, prepare
from scripts.origin_report import motion_summary
from scripts.plate_origins import monitor, record
from scripts.preview_plates import overrides


def parameters(spec):
    changes = overrides(spec)
    for k in changes:
        if k.startswith('start_'):
            raise ValueError(f'{k} is replaced by the historical initialization')
    return changes


def comparison(earth, model):
    """Measure both surfaces and the sensitivity to holding global land share fixed."""
    result = {}
    for k in (1, 3):
        a, b = (reduce_grid(z, k) if k > 1 else z for z in (earth, model))
        r = readings(a)
        shift = shoreline(b, r['raw']['land_pct']/100)
        result[str(k)] = dict(Earth=r, model=readings(b), shift_m=shift, matched=terrain(b-shift))
    return result


def poster(out, earth, model, row):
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
    for col, (band, color) in enumerate(zip(labels, COLORS[4:], strict=True)):
        x = .227+.124*col
        fig.add_artist(plt.Rectangle((x, .273), .111, .04, color=color, transform=fig.transFigure))
        label(x+.0555, .242, band, 10, False, 'center')
        for n, key in enumerate(('Earth', 'model')):
            pct = row[key]['raw']['bands_pct_land'][col]
            label(x+.0555, .185-.05*n, '<0.1%' if 0 < pct < .05 else f'{pct:.1f}%', 12, True, 'center')
    for n, name in enumerate(names):
        label(.04, .185-.05*n, name, 11)
    label(.04, .07, 'Enclosed water excludes the largest connected ocean. These depressions may be dry. '
          'The simulator generates heights independently.', 10)
    label(.04, .033, 'Scotese & Wright (2018) PALEOMAP, regridded and coloured under CC BY 4.0    /    '
          'Initial plates and ocean ages from Müller et al. (2019)', 10)
    fig.savefig(out/'start.png', dpi=125)
    plt.close(fig)


def report(out, arm, index, first=None):
    ages = AGES if first is None else [250]
    earth = np.stack([read_earth(age) for age in ages])
    model = model_maps(arm, 0, index) if first is None else [reduce_grid(first[index], 4)]
    rows = [dict(age=age, **comparison(a, b)) for age, a, b in zip(ages, earth, model, strict=True)]
    initial = rows[0]['1']
    poster(out, earth[0], model[0], initial)
    data = dict(frames=rows)
    for name in ('Earth', 'model'):
        r = initial[name]['raw']
        print(f"{name} at 250 Ma   median {r['median_m']:.0f} m   above 1 km {r['above_1km_pct_land']:.1f}%"
              f"   small islands {r['small_islands']}   enclosed water bodies {r['enclosed']}")
    if first is None:
        info = json.loads((arm/'seed0/history.json').read_text())
        if info['perturbation'] != 0 or [r['t'] for r in info['series']] != list(range(-250, 1)):
            raise ValueError('Expected an unperturbed, complete Earth start')
        data.update(source=str(arm.resolve()), changes=info.get('changes', {}),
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
        viewer(out, motion, stats, grids, {'Earth': 'Reconstructed Earth', 'model': 'Earth Start'},
               'model', {'Central': ['model']}, profiles=profiles)
    (out/'terrain.json').write_text(json.dumps(data, indent=2, allow_nan=False))


def main(argv=None):
    parser = argparse.ArgumentParser(description=__doc__)
    mode = parser.add_mutually_exclusive_group()
    mode.add_argument('--initial-only', action='store_true', help='Solve and compare the first frame only')
    mode.add_argument('--from-run', type=Path, help='Report an existing Earth Start or Plate Origins folder')
    parser.add_argument('--out', type=Path, help='New output directory')
    parser.add_argument('--arm', type=parameters, help='Comma-separated parameter changes, e.g. water_load_rule=column')
    args = parser.parse_args(argv)
    if args.from_run and args.arm:
        parser.error('Cannot change parameters when reporting saved maps')
    out = args.out or OUTPUTS/datetime.now().strftime('earth-start-%Y%m%d-%H%M%S-%f')
    out.mkdir(parents=True, exist_ok=False)
    print(out, flush=True)
    arm = (args.from_run or out)/'historical'
    first = None
    if not args.from_run:
        prepare(out/'initial.npz')
        sim, meta = historical(out/'initial.npz', 0, args.arm)
        meta.update(changes=args.arm or {})
        (out/'initial.json').write_text(json.dumps(dict(**meta, **monitor(sim, sim.state())), indent=2))
        if args.initial_only:
            first = sim.state()['elevation_m']
        else:
            record(sim, arm, 0, meta, progress=True)
        del sim
    report(out, arm, equirect_nodes(CubeSphere(217), 720), first)


if __name__ == '__main__':
    main()
