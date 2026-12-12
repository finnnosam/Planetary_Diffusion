"""Measure and display the plate origin trials, using the pass 169 protocol."""
import argparse
import json
from pathlib import Path

import numpy as np

from planet_grid.fields import equirect_nodes, nearest_nodes
from planet_grid.paths import OUTPUTS
from planet_grid.sphere_graph import CubeSphere
from planet_reviews.geography import Geo
from scripts.earth_drift import AGES, SEEDS, REFERENCE, snapshot, model_stage, points
from scripts.earth_history import (encode, model_maps, read_earth, reduce_grid, statistics, viewer,
                                   code, projection, COLORS)
from scripts.plate_origins import ROOT, FIELDS

COLD = [f'cold{s}' for s in SEEDS]
WARM = [f'warm{s}' for s in SEEDS]
PERTURBED = [f'variant{i}' for i in range(1, 7)]
GROUPS = {'Central': ['central'], 'Perturbed': PERTURBED, 'Cold': COLD, 'Warm': WARM}
LABELS = {'Earth': 'Earth · PALEOMAP', 'central': 'Earth start · baseline',
          **{s: f'Earth start · {v}' for s, v in zip(PERTURBED, ('A+', 'A−', 'B+', 'B−', 'C+', 'C−'))},
          **{s: f'{s[:-4].title()} · {s[-4:]}' for s in COLD+WARM}}


def mask_difference(z1, z2, area):
    return 100*float(area[(z1 > 0) != (z2 > 0)].sum()/area.sum())


def mean(values):
    return float(np.mean(values))


def motion_summary(rows):
    def average(part, key='separation_km'):
        return mean([r[key] for r in part])
    motion = average(rows)
    other = average(rows, 'different')
    return dict(motion=motion, early=average(rows[:10]), recent=average(rows[-4:]),
                different_pct=100*other, conditional=motion/other if other else None,
                min_coverage=min(r['coverage'] for r in rows), travel=average(rows, 'travel_km'))


def measures(arm, seed, geo, central=None):
    g = geo.g
    maps, rows, difference = [], [], []
    for age in AGES:
        with np.load(snapshot(arm, seed, age)) as d:
            z, c, pid, t = (d[k] for k in ('elevation_m', 'continental', 'plate_id', 'crust_thickness_m'))
            if central is not None:
                with np.load(snapshot(central, 0, age)) as ref:
                    difference.append(mask_difference(z, ref['elevation_m'], g.area))
                    if age == 250:
                        for k in FIELDS:
                            np.testing.assert_array_equal(d[k], ref[k], err_msg=f'Initial field {k}')
        a = g.area[c]
        rows.append(dict(age=age, continent=100*float(a.sum()/g.area.sum()), volume=float(a@t[c]/1e9),
                         largest=100*float(np.bincount(pid[c], weights=a).max()/a.sum())))
        if age <= 40:
            maps.append(geo.measures(z.astype(float)))
    assert len(maps) == 9
    start, end = rows[0], rows[-1]
    result = dict(start_continent=start['continent'], end_continent=end['continent'],
                  volume_change_pct=100*(end['volume']/start['volume']-1),
                  largest_start=start['largest'], largest_end=end['largest'],
                  window={k: mean([v[k] for v in maps]) for k in maps[0]}, endpoint=maps[-1], history=rows)
    if difference:
        result.update(disagreement_pct=difference,
                      exceeds_five_myr=next((250-t for t, x in zip(AGES, difference) if x > 5.), None))
    if arm != REFERENCE:
        info = json.loads((arm/f'seed{seed}/history.json').read_text())
        series = info['series']
        if len(series) != 251 or series[-1]['t']-series[0]['t'] != 250:
            raise ValueError('Incomplete trajectory')
        result.update(relief=info.get('relief'), peak=max(r['peak'] for r in series), minimum=min(r['minimum'] for r in series),
                      peak_warnings=[i for i, r in enumerate(series) if r['peak'] > 8850.],
                      empty_columns=[i for i, r in enumerate(series) if r['minimum'] == 0.],
                      margin_budget=info['margin_budget'])
    return result


def summarize(motion, stats, metrics):
    rows = {}
    for name, stages in motion.items():
        s = stats[name]['1']
        rows[name] = dict(**motion_summary(stages), turnover=s['10'], early_land=s['early'],
                          recent_land=s['recent'], turnover3=stats[name]['3']['10'],
                          **{k: metrics[name]['window'][k] for k in
                             ('land', 'lowflat4', 'low_far300', 'high2', 'high4', 'islands', 'crossings')})
    lines = []
    for key in rows['Earth']:
        col = {s: r[key] for s, r in rows.items()}
        values = [col['Earth']]+[mean([col[s] for s in group]) for group in (COLD, WARM, ['central'], PERTURBED)]
        spread = [col[n] for n in PERTURBED]
        lines.append(f'{key:16}'+''.join(f'{v:10.3f}' for v in [*values, min(spread), max(spread)]))
    print('                     Earth      Cold      Warm   Central   Perturb       Min       Max')
    print('\n'.join(lines))
    for key in ('turnover', 'motion'):
        cold = mean([rows[s][key] for s in COLD])
        gap = rows['Earth'][key]-cold
        for label, group in GROUPS.items():
            if group == COLD:
                continue
            avg = mean([rows[s][key] for s in group])
            print(key, label, 'fraction of gap recovered', round((avg-cold)/gap, 3),
                  'ratio to Earth', round(avg/rows['Earth'][key], 3))
        print('Paired increases', sum(rows[w][key] > rows[c][key] for c, w in zip(COLD, WARM)))
    return rows


def write_table(root, rows, metrics):
    """Keep warnings visible even when they fell between displayed maps."""
    text = ['# Initial conditions and continental motion', '',
            '[Open the interactive comparison](index.html) · [Maps](origins.png) · [Sensitivity](sensitivity.png)',
            '', ('Historical starts use 250 Ma PALEOMAP relief to infer starting crust. '
                 if metrics['central']['relief'] else 'Historical starts are independent of PALEOMAP. ')+
            'Earth uses the Müller rotation model, PALEOMAP land masks and modern ETOPO terrain. '
            'Simulation terrain averages nine saves over the final 40 Myr. Motion measures absolute '
            'change in great-circle distance between continental points every ten Myr. '
            'Turnover divides gained plus lost land by the sum of the two land areas.', '',
            '| World | Motion (km) | First 100 | Last 40 | Turnover (%) | Land (%) | Low flat (%) | ≥2 km (%) | ≥4 km (%) |',
            '| --- | ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: |']
    for name, group in [('Earth', ['Earth']), ('Cold mean', COLD), ('Warm mean', WARM),
                        ('Earth start', ['central']), ('Variant mean', PERTURBED),
                        *((LABELS[s], [s]) for s in COLD+WARM+PERTURBED)]:
        cells = [mean([rows[s][k] for s in group])*(100 if k == 'land' else 1)
                 for k in ('motion', 'early', 'recent', 'turnover', 'land', 'lowflat4', 'high2', 'high4')]
        text.append('| '+name+' | '+' | '.join(f'{v:.2f}' for v in cells)+' |')
    text.extend(['', '## Sensitivity', '', 'The six variants start with the same surface and random streams. '
                 'Only the velocity vectors change, in three opposite pairs. Entries are percentages of the '
                 'whole globe whose land status differs from the unperturbed run on the native grid.', '',
                 '| Variant | 10 Myr | 50 Myr | 100 Myr | 250 Myr | First save above 5% |',
                 '| --- | ---: | ---: | ---: | ---: | ---: |'])
    for s in PERTURBED:
        values = metrics[s]['disagreement_pct']
        cells = [f'{values[AGES.index(250-t)]:.2f}' for t in (10, 50, 100, 250)]
        crossing = metrics[s]['exceeds_five_myr']
        text.append('| '+LABELS[s]+' | '+' | '.join(cells)+f' | {crossing if crossing else "Never"} |')
    text.extend(['', '## Diagnostic limits', '',
                 'Warm runs retain both the mature plate layout and mantle history. The historical runs '
                 'infer continental thickness, thermal ages and sediment. Initial velocities use the first '
                 'one-Myr stage. The empirical rift schedule applies to all three experiments. '
                 'These are diagnostic runs with partial snapshots. The production adoption checks do not run here.', '',
                 'The following warnings use every step, in Myr since the beginning of the measured interval.'])
    for s in WARM+['central']+PERTURBED:
        r = metrics[s]
        if r['peak_warnings']:
            text.append(f"- {LABELS[s]} exceeded 8,850 m at {r['peak_warnings']} Myr (peak {r['peak']:,.0f} m).")
        if r['empty_columns']:
            text.append(f"- {LABELS[s]} had zero minimum crust thickness at {r['empty_columns']} Myr.")
    (root/'results.md').write_text('\n'.join(text)+'\n', encoding='utf-8')


def poster(out, maps, rows):
    import matplotlib
    matplotlib.use('Agg')
    import matplotlib.pyplot as plt
    from matplotlib.colors import to_rgba_array
    from matplotlib.patches import Patch

    # Choose the same seed in both columns using only the original window.
    cold = min(COLD, key=lambda s: abs(rows[s]['motion']-mean([rows[k]['motion'] for k in COLD])))
    warm = 'warm'+cold[-4:]
    ink, paper = '#19354a', '#f7f6f1'
    fig = plt.figure(figsize=(16, 11.4), facecolor=paper)
    fig.text(.04, .945, 'How much does the starting world matter?', fontsize=24, weight='bold', color=ink)
    fig.text(.04, .905, 'Elapsed time from each start   /   Common 1° grid   /   Each column keeps its own fixed frame',
             fontsize=13, color=ink)
    mask, i, j = projection(340)
    palette = to_rgba_array(COLORS)
    for col, (label, name) in enumerate(zip(['Reconstructed Earth', 'Earth start', 'Cold '+cold[-4:],
                                            'Warm '+warm[-4:]], ['Earth', 'central', cold, warm])):
        x = .085+.222*col
        fig.text(x+.106, .847, label, fontsize=15, color=ink, weight='bold', ha='center')
        for row, elapsed in enumerate([0, 100, 200, 250]):
            y = .665-.17*row
            ax = fig.add_axes([x, y, .213, .16])
            image = np.zeros((*mask.shape, 4))
            image[mask] = palette[code(maps[name][AGES.index(250-elapsed)][i, j])]
            ax.imshow(image, interpolation='nearest')
            ax.axis('off')
            if not col:
                fig.text(.077, y+.08, 'Start' if not elapsed else f'{elapsed} Myr', color=ink, weight='bold',
                         ha='right', fontsize=12)
        fig.text(x+.106, .127, f"{rows[name]['motion']:.0f} km per 10 Myr", ha='center', fontsize=13, color=ink)
    fig.text(.528, .1, 'Mean absolute change in distance between continental points', ha='center', fontsize=11, color=ink)
    bands = ['≤ −4 km', '−4 to −2', '−2 to −0.2', 'Shelf', '0–200 m', '200–500', '0.5–1 km', '1–2', '2–4', '>4']
    fig.legend(handles=[Patch(color=c, label=k) for c, k in zip(COLORS, bands)], loc='center',
               bbox_to_anchor=(.53, .063), ncol=len(bands), handlelength=1, columnspacing=1, fontsize=11,
               frameon=False, labelcolor=ink)
    fig.text(.53, .018, 'PALEOMAP elevations by Scotese & Wright (2018) · CC BY 4.0 · Plate reconstruction by Müller et al. '
             '(2019) · Warm continues the cold world for another 250 Myr', ha='center', fontsize=10, color=ink)
    fig.savefig(out/'origins.png', dpi=130)
    plt.close(fig)


def ensemble_figure(root, metrics, rows):
    """Spatial divergence alongside summary statistics, including the individual worlds."""
    import matplotlib
    matplotlib.use('Agg')
    import matplotlib.pyplot as plt

    ink, paper = '#19354a', '#f7f6f1'
    colors = ['#00796b', '#bc562e', '#526db0']
    fig = plt.figure(figsize=(13, 8), facecolor=paper)
    fig.text(.062, .925, 'One starting map, six small changes in velocity', fontsize=21, color=ink, weight='bold')
    fig.text(.062, .875, 'Each pair nudges the initial plate velocities by 1% in opposite directions. '
             'All other starting fields are identical.', color=ink, fontsize=12)
    ax = fig.add_axes([.083, .51, .84, .27], facecolor=paper)
    ax.set_title('Land or water differs from the unperturbed run   /   % of the globe', loc='left',
                 pad=10, color=ink, weight='bold')
    for i, key in enumerate(PERTURBED):
        ax.plot(250-np.array(AGES), metrics[key]['disagreement_pct'], color=colors[i//2],
                ls='--' if i%2 else '-', lw=2, label=LABELS[key].split()[-1])
    ax.set_xlim(0, 250)
    ax.set_ylim(bottom=0)
    ax.set_xlabel('Million years since the start', color=ink)
    ax.legend(frameon=False, ncol=3, loc='lower right', labelcolor=ink)
    ax.grid(axis='y', alpha=.23)
    data = [('motion', 'Separation change (km)'), ('turnover', 'Land turnover (%)'),
            ('lowflat4', 'Low flat interior (%)'), ('high4', 'Land above 4 km (%)')]
    for j, (metric, title) in enumerate(data):
        ax = fig.add_axes([.098+.226*j, .135, .19, .215], facecolor=paper)
        ax.set_title(title, color=ink, fontsize=11, weight='bold', pad=12)
        ax.axvline(rows['Earth'][metric], color=ink, ls='--', lw=1.25)
        for y, group in enumerate((COLD, WARM, ['central'], PERTURBED)):
            for k, key in enumerate(group):
                offset = 0 if len(group) == 1 else (k-2.5)*.093
                color = colors[k//2] if group == PERTURBED else ink if key == 'central' else '#788f9b'
                ax.scatter(rows[key][metric], y+offset, color=color, edgecolor=paper, s=50, lw=.7)
        ax.set_xlim(left=0., right=1.10*max(v[metric] for v in rows.values()))
        ax.set_yticks(range(4), ['Cold', 'Warm', 'Earth start', 'Variants'] if j == 0 else [])
        ax.set_ylim(3.6, -.6)
        ax.grid(axis='y', alpha=.2)
    for ax in fig.axes:
        ax.tick_params(length=0, labelcolor=ink, pad=6, labelsize=10)
        ax.spines[:].set_visible(False)
        ax.set_axisbelow(True)
    fig.text(.062, .045, 'Dashed vertical lines mark Earth. Motion and turnover use 10 Myr intervals. '
             'Terrain shares use the final 40 Myr and modern ETOPO.', fontsize=10, color=ink)
    fig.savefig(root/'sensitivity.png', dpi=130)
    plt.close(fig)


def build(root, atlas):
    control = json.loads((atlas/'motion.json').read_text())
    reference = json.loads((REFERENCE.parent/'reviews/geography.json').read_text())
    g = CubeSphere(217)
    geo = Geo(g)
    index = equirect_nodes(g, 720)
    xyz = points(2400)
    idx = nearest_nodes(g, xyz)
    motion = {'Earth': control['Earth']}
    metrics = {'Earth': dict(window=reference['earth'])}
    maps = {'Earth': np.stack([read_earth(t) for t in AGES])}
    for name in COLD+WARM+['central']+PERTURBED:
        if name in COLD+WARM:
            seed = int(name[-4:])
            arm = REFERENCE if name in COLD else root/'warm'
        else:
            seed = 0 if name == 'central' else int(name[-1])
            arm = root/'historical'
        metrics[name] = measures(arm, seed, geo, arm if name in PERTURBED else None)
        maps[name] = model_maps(arm, seed, index)
        if name in COLD:
            motion[name] = control[str(seed)]
            with np.load(snapshot(arm, seed, 0)) as a, np.load(snapshot(root/'warm', seed, 250)) as b:
                for field in FIELDS:
                    np.testing.assert_array_equal(a[field], b[field])
        else:
            motion[name] = [dict(age=t, **model_stage(arm, seed, t, xyz, idx)) for t in range(250, 0, -10)]
        print(name, 'finished', flush=True)
    stats = {s: {str(k): statistics(z if k == 1 else reduce_grid(z, k)) for k in (1, 3)}
             for s, z in maps.items()}
    rows = summarize(motion, stats, metrics)
    for filename, obj in [('motion', motion), ('turnover', stats), ('metrics', metrics), ('summary', rows)]:
        (root/(filename+'.json')).write_text(json.dumps(obj, indent=2, allow_nan=False))
    poster(root, maps, rows)
    ensemble_figure(root, metrics, rows)
    write_table(root, rows, metrics)
    grids = {s: [encode(z) for z in frames] for s, frames in maps.items()}
    viewer(root, motion, stats, grids, LABELS, 'central', GROUPS, conditioned=bool(metrics['central']['relief']))


if __name__ == '__main__':
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--out', type=Path, default=ROOT)
    parser.add_argument('--atlas', type=Path, default=OUTPUTS/'earth-history')
    args = parser.parse_args()
    build(args.out, args.atlas)
