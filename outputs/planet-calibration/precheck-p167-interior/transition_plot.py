"""Render the controlled and moving-world arc comparisons. Run after convert.py conversion.json."""
import json
import os
import sys
from concurrent.futures import ProcessPoolExecutor
from pathlib import Path

import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
import numpy as np
from pairs import read


def draw(sites, pairs, output):
    ink, muted, sea, earth = '#14334c', '#446376', '#006a79', '#ae482b'
    paper, grid = '#faf9f4', '#d8dfdd'
    fig = plt.figure(figsize=(12, 7), facecolor=paper)
    fig.text(.056, .919, 'Why do some islands sink as their crust thickens?', size=21,
             weight='bold', color=ink)
    fig.text(.056, .866, 'Six development worlds    /    Current model    /    Each line or dot represents one world',
             color=muted, size=12)
    left = fig.add_axes([.092, .272, .35, .455], facecolor=paper)
    right = fig.add_axes([.575, .272, .36, .455], facecolor=paper)
    for ax in [left, right]:
        ax.spines[:].set_visible(False)
        ax.tick_params(length=0, labelsize=10, colors=ink, pad=9)
        ax.set_axisbelow(True)
        ax.grid(axis='y', color=grid)
    fig.text(.055, .794, '01   Hold thickness fixed at 20 km', color=ink, size=14, weight='bold')
    fig.text(.534, .794, '02   Follow thickening crust for 5 Myr', color=ink, size=14, weight='bold')
    left.axhspan(-8, 0, color='#e0eef1')
    left.axhline(0, color='#6694a5', lw=1.1)
    left.text(.98, .678, 'Sea level', ha='right', transform=left.transAxes, color=muted, size=10)
    for row in sites:
        y = [row['ocean']/1000, row['converted']/1000]
        left.plot([0, 1], y, color='#68828c', alpha=.75, lw=1.5)
        left.scatter([0, 1], y, c=[sea, earth], s=38, edgecolor=paper, lw=.7, zorder=3)
    left.set(xlim=(-.26, 1.26), ylim=(-8, 4))
    left.set_xticks([0, 1], ['Oceanic', 'Continental'])
    left.set_yticks(range(-8, 5, 2), [f'{y} km' for y in range(-8, 5, 2)])
    fall = np.mean([r['drop'] for r in sites])/1000
    left.text(.07, .274, f'{fall:.1f} km drop', transform=left.transAxes, size=14, weight='bold', color=ink)
    left.text(.07, .21, 'at the type change', transform=left.transAxes, size=10, color=ink)
    right.set(ylim=(0, 83), xlim=(-.5, 1.5))
    right.set_yticks(range(0, 81, 20), [f'{y}%' for y in range(0, 81, 20)])
    right.set_xticks([0, 1], ['Stayed oceanic', 'Became continental'])
    for j, (key, color) in enumerate([('ocean grow', sea), ('switch grow', earth)]):
        rates = np.array([r[key][3] for r in pairs])*100
        right.bar(j, rates.mean(), width=.63, color=color, alpha=.15)
        right.plot([j-.315, j+.315], [rates.mean()]*2, color=color, lw=2.5, clip_on=False)
        right.scatter(j+np.linspace(-.21, .21, 6), rates, s=42, c=color, edgecolor=paper, lw=.9,
                      clip_on=False, zorder=3)
        right.text(j, rates.mean()+5, f'{rates.mean():.1f}%', size=14, weight='bold', color=color, ha='center',
                   bbox=dict(facecolor=paper, edgecolor='none', pad=1))
    fig.text(.055, .157, 'Median elevation in each world before and after\nconversion, with surroundings held fixed.',
             color=ink, size=10.5, linespacing=1.45)
    fig.text(.534, .157, 'Share falling at least 2 km in the moving simulations.\nBars average the six worlds equally.',
             color=ink, size=10.5, linespacing=1.45)
    fig.text(.055, .055, 'Starting oceanic crust 15–20 km thick. Five-million-year changes include erosion, deposition and sampling as plates move.',
             size=10, color=muted)
    fig.savefig(output, dpi=160)
    plt.close(fig)


if __name__ == '__main__':
    os.environ['NUMBA_NUM_THREADS'] = '1'
    sites = json.loads(Path(sys.argv[1]).read_text())
    with ProcessPoolExecutor(2) as pool:
        pairs = list(pool.map(read, range(1001, 1007)))
    draw(sites, pairs, sys.argv[2])
