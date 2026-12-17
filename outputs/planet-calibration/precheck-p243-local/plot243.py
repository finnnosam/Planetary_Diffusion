"""Plot the three kinds of evidence separately."""
import csv
import json
from pathlib import Path
import sys

import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
import numpy as np

OUT = Path(__file__).resolve().parents[2]/'earth-local-243'
COLORS = ('#657587', '#00776f', '#bc611c')
INK = '#152f40'


def read(path):
    with path.open() as f:
        return list(csv.DictReader(f))


def persistent(series):
    return 100*np.minimum(series[:-1], series[1:])


def draw(sweep):
    fig, axes = plt.subplots(2, 2, figsize=(12, 7.6))
    fig.subplots_adjust(top=.83, bottom=.115, left=.075, right=.967, hspace=.63, wspace=.245)
    fig.text(.075, .935, 'Local plate contacts across three kinds of run',
             fontsize=19, fontweight='bold', color=INK)
    fig.text(.075, .892, 'Pass 243    /    46 km grid    /    Fixed water volume    /    250 Myr for generated and free runs',
             fontsize=11, color=INK)
    for ax in axes.flat:
        ax.spines[:].set_visible(False)
        ax.tick_params(length=0, pad=6, colors=INK)
        ax.grid(axis='y', color='#e3e8ec', lw=.8)
        ax.set_axisbelow(True)
    ax, bx, cx, dx = axes.flat
    for chart, title in zip(axes.flat, ('Generated worlds  ·  peak elevation (km)',
                                      'Generated worlds  ·  detached area (%)',
                                      'Free Earth  ·  detached area (%)',
                                      'Prescribed Earth  ·  opposing slab mass (%)')):
        chart.set_title(title, loc='left', color=INK, fontsize=12, fontweight='bold', pad=12)
    for axis, limit in [(ax, 8.85), (bx, 1), (cx, 1)]:
        axis.axhline(limit, ls='--', lw=1, color='#a54046')
    seeds = np.arange(1001, 1007)
    for k, (rule, title) in enumerate([('nearest', 'Control'), ('local', 'Local contacts')]):
        heights, detached = [], []
        for seed in seeds:
            series = json.loads((sweep/f'claim_rule-{rule}'/f'seed{seed}/stats.json').read_text())['series']
            assert len(series) == 251
            heights.append(max(x['max_elevation_m'] for x in series)/1000)
            detached.append(persistent([x['detached_area_frac'] for x in series]).max())
        for a, values in [(ax, heights), (bx, detached)]:
            a.bar(seeds+(k-.5)*.36, values, width=.34, color=COLORS[k], label=title)
            a.set_xticks(seeds, seeds)
        rows = read(OUT/'flux.csv')
        areas = ['global', 'East Asia', 'Andes']
        values = [next(float(x['pct']) for x in rows if x['arm'] == ['control', 'transport'][k]
                       and x['region'] == region) for region in areas]
        bars = dx.bar(np.arange(3)+(k-.5)*.36, values, width=.34, color=COLORS[k])
        dx.bar_label(bars, labels=[f'{x:.2f}' for x in values], color=INK, padding=3, fontsize=9)
        dx.set_xticks(range(3), ['Global', 'East Asia', 'Andes'])
        dx.set_ylim(0,50)
    for k, (name, title) in enumerate([('nearest', 'Control'), ('supported', 'Local contacts'),
                                        ('local', 'Before support check')]):
        r = read(OUT/f'free-{name}/history.csv')
        times = [-float(x['t']) for x in r]
        assert len(r) == 251
        cx.plot(times[1:], persistent([float(x['detached']) for x in r]), color=COLORS[k],
                label=title, linewidth=1.5)
    cx.set_xlim(250, 0)
    cx.set_ylim(bottom=0)
    for a in [ax, bx, cx]:
        a.legend(loc='lower left', bbox_to_anchor=(0, -.29), ncol=3, frameon=False, borderaxespad=0, fontsize=9)
    dx.text(0, -.26, '42 Ma restart, comparing trench entries at 32–8 Ma', transform=dx.transAxes, color=INK, fontsize=9)
    fig.text(.075, .022, 'Dashed lines mark the 8.85 km and 1% checks. Detached area must persist for two steps. Free Earth runs from 250 Ma to today.',
             color=INK, fontsize=9)
    fig.savefig(OUT/'checks.png', dpi=145)


if __name__ == '__main__':
    draw(Path(sys.argv[1]))
