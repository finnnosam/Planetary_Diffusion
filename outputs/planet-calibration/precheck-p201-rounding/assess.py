"""Cross-check the paired prescribed logs, mark the experimental atlas and read the pass 201 limits."""
import json
from pathlib import Path
import sys
from unittest.mock import patch

import numpy as np

from planet_grid.sphere_graph import CubeSphere
from scripts import earth_motion as atlas

HERE = Path(__file__).parent


def read(root, folder, mode):
    records = [json.loads(line) for line in (root/folder/'history.jsonl').read_text().splitlines()]
    audit = json.loads((HERE/f'full-{mode}.json').read_text())
    assert len(records) == 251 and len(audit['steps']) == 240
    for age, (step, obs) in enumerate(zip(audit['steps'], records[11:], strict=True)):
        assert step['arrival'] == -obs['t'] == 239-age and obs['complete_host_search']
        assert obs.get('experimental_assignment') == ('pass-201' if mode == 'both' else None)
        assert step['high'] == obs['before_erosion']['peak_m'] and step['node'] == obs['before_erosion']['node']
        assert step['peak'] == obs['peak'] and step['minimum'] == obs['minimum']
        assert step['mismatch'] == obs['mismatch_pct'] and step['moved'] == obs['transfer_km2']
    return records, audit


def assess(root, build):
    control, normal = read(root, 'complete', 'original')
    trial, combined = read(root, 'rounded', 'both')
    assert control[:11] == trial[:11]
    for a, b in zip(control[11:], trial[11:], strict=True):
        for k in ('reference_plates', 'missing_pct', 'network_pct', 'network_missing',
                  'approximate_pct', 'network_error_km_myr'):
            assert a[k] == b[k]
    if build:
        with patch.object(atlas, 'LABELS', (*atlas.LABELS[:2], 'Prescribed · trial 201')):
            atlas.compare(root, 'rounded')
    old, new = (json.loads((root/f'comparison-{k}/metrics.json').read_text()) for k in ('complete', 'rounded'))
    assert old['integrity']['free'] == new['integrity']['free']
    assert new['labels'][2] == 'Prescribed · trial 201'
    limits = {}
    for scale in ('1', '3'):
        for age, maps in old['terrain'][scale].items():
            assert maps[:2] == new['terrain'][scale][age][:2]
        for kind in ('raw', 'marine'):
            a, b = (result['scores'][scale][kind] for result in (old, new))
            assert a['free'] == b['free'] and a['dates'] == b['dates'] == list(range(240, -1, -10))
            print(scale, kind, 'errors, free then prescribed, ordinary and trial')
            for k in atlas.METRICS:
                print(k, *(round(d[k], 3) for d in [a['free'], a['prescribed'], b['prescribed']]))
            print('wins', a['lower'], b['lower'])
            limits[scale+' '+kind] = b['improved']
    steps = normal['steps'], combined['steps']
    for k in ('eroded', 'excess', 'high', 'cut', 'material', 'peak', 'mismatch', 'minimum'):
        fn = {'eroded': sum, 'excess': sum, 'mismatch': np.mean, 'minimum': min}.get(k, max)
        a, b = (fn([r[k] for r in rows]) for rows in steps)
        print(k, a, b, (b/a-1.)*100.)
        if k in ('eroded', 'excess', 'high'):
            limits[k] = b < a
        elif k in ('cut', 'material'):
            limits[k] = b <= a
        elif k == 'mismatch':
            limits[k] = b-a <= .5
        elif k == 'minimum':
            limits[k] = b > 0.
    towers = [(r['t'], s['peak'], r['peak']) for s, r in zip(control, trial, strict=True)
              if r['peak'] > max(8850., s['peak'])]
    print('new finished highs over the limit', towers)
    limits['towers'] = not towers
    residual = max(max(r['crust'], r['sediment']) for r in combined['steps'])
    limits['volume'] = residual < 1.e-6
    print('highest relative stage residual', residual)
    spacing = np.sqrt(CubeSphere(217).area.mean())/1.e3
    for name in ('records', 'hidden'):
        group = combined[name]
        distance = np.average([r['travel_km'] for r in group], weights=[r['area_km2'] for r in group])
        print(name, len(group), distance, 'km', spacing, 'km spacing')
        limits[name] = distance < spacing
    for name in ('misses', 'miss_volume', 'multi_abs', 'single_abs', 'actual_abs'):
        print(name, 'thick sed rock cold arc_load', np.sum([r[name] for r in combined['hidden']], axis=0))
    print('Failed criteria', [k for k, v in limits.items() if not v])
    return steps


def plot(steps, destination):
    import matplotlib
    matplotlib.use('Agg')
    import matplotlib.pyplot as plt
    from matplotlib.lines import Line2D

    colors = ['#ac4f23', '#056880']
    ink, muted, paper = '#162f3e', '#536d78', '#fbfaf6'
    fig, panels = plt.subplots(2, 1, figsize=(12, 6.8), height_ratios=[1.5, 1], sharex=True, facecolor=paper)
    fig.subplots_adjust(left=.075, right=.94, bottom=.16, top=.765, hspace=.42)
    fig.text(.055, .917, 'How do plate transfers affect the highest peaks?', color=ink, weight='bold', size=19)
    fig.text(.055, .855, 'Prescribed Earth   /   Same reconstruction and starting crust   /   240 one-million-year steps',
             color=muted, size=11)
    legend = [Line2D([0], [0], color=c, lw=3) for c in colors]
    fig.legend(legend, ['Ordinary assignment', 'Redistributed trial'], ncol=2, loc='center right',
               bbox_to_anchor=(.958, .805), frameon=False, labelcolor=ink, fontsize=10)
    ages = [r['arrival'] for r in steps[0]]
    for ax, (k, title) in zip(panels, [('high', 'Highest point before erosion, km'),
                                       ('peak', 'Highest point on the finished map, km')], strict=True):
        ax.set_facecolor(paper)
        ax.set_axisbelow(True)
        ax.spines[:].set_visible(False)
        ax.tick_params(axis='both', length=0, pad=7, colors=muted)
        ax.grid(axis='y', color='#d8dedc', lw=.8)
        ax.set_xlim(240, 0)
        ax.set_xticks(range(240, -1, -20), [str(t) if t else 'Today' for t in range(240, -1, -20)])
        ax.set_title(title, color=ink, weight='bold', loc='left', pad=10, size=12)
        for rows, c in zip(steps, colors, strict=True):
            values = np.array([r[k] for r in rows])/1.e3
            ax.plot(ages, values, lw=1.3, alpha=.87, color=c)
            i = np.argmax(values)
            ax.scatter(ages[i], values[i], color=c, s=32, edgecolor=paper, zorder=5)
        ax.set_ylim(bottom=0., top=ax.get_ylim()[1]*1.03)
    panels[-1].axhline(8.85, color=ink, lw=1., linestyle=(0, (3, 3)))
    panels[-1].set_xlabel('Millions of years ago', labelpad=10, color=muted)
    fig.text(.055, .029, 'The dashed line marks the 8.85 km limit for finished elevations. The two panels use different scales.',
             color=muted, size=10)
    fig.savefig(destination, dpi=130)
    plt.close(fig)


if __name__ == '__main__':
    path = Path(sys.argv[1])
    plot(assess(path, '--build' in sys.argv), path/'comparison-rounded'/'peaks.png')
