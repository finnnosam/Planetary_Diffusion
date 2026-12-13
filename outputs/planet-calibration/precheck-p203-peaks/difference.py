"""Read stored and between-save maxima on the verified exact worlds and coupled Earth."""
import json
from pathlib import Path
import sys

import numpy as np

from planet_grid.paths import OUTPUTS
from tools.max_elevation import run_max


def compare(seed_dir, history):
    maps = {}
    for file in (seed_dir/'snapshots').glob('t*.npz'):
        with np.load(file) as d:
            maps[float(d['time_myr'])] = float(d['elevation_m'].max())
    assert len(maps) == 30 and len(history) == 251
    assert set(history) == set(range(-250, 1))
    assert all(history[t] == v for t, v in maps.items())
    assert run_max(seed_dir)[0] == max(maps.values())
    a = max(maps, key=maps.get)
    b = max(history, key=history.get)
    print(seed_dir.name, 'saved', round(maps[a], 2), a, 'all', round(history[b], 2), b,
          'missed', round(history[b]-maps[a], 2), 'steps over limit', sum(x > 8850. for x in history.values()))
    return maps[a], history[b], b


def records(cache):
    root = Path(json.loads((cache/'verified.json').read_text())['source'])
    for seed in range(1001, 1007):
        sdir = root/f'seed{seed}'
        with np.load(sdir/'snapshots/t-0250.0.npz') as start:
            heights = {-250: float(start['elevation_m'].max())}
        audit = json.loads((cache/f'audit-{seed}.json').read_text())
        heights.update({r['t']: r['peak'] for r in audit['steps']})
        yield compare(sdir, heights)
    free = OUTPUTS/'earth-motion-195/historical/seed0'
    yield compare(free, {r['t']: r['peak'] for r in json.loads((free/'history.json').read_text())['series']})


def chart(rows, out):
    import matplotlib as mpl
    mpl.use('Agg')
    from matplotlib import pyplot as plt
    from matplotlib.lines import Line2D

    paper, ink, gray, color, warn = '#FCFBF7', '#172F3C', '#637783', '#006C83', '#BD4219'
    fig = plt.figure(figsize=(11, 5.75), facecolor=paper)
    ax = fig.add_axes([.165, .212, .61, .535], facecolor=paper)
    ax.set(xlim=(5000, 9380), ylim=(-.62, 6.66))
    ax.set_xticks(range(5000, 9100, 1000), [f'{v:,}' for v in range(5000, 9100, 1000)])
    ax.set_yticks(range(6, -1, -1), [f'World {s}' for s in range(1001, 1007)]+['Free Earth'])
    ax.tick_params(length=0, pad=9, labelsize=10, colors=ink)
    ax.spines[:].set_visible(False)
    ax.grid(axis='x', color='#D9E0DE', lw=.7)
    ax.axhline(.5, color='#B6C1C4', lw=.7)
    ax.axvline(8850., color=warn, linestyle=(0, (3, 3)), lw=1.25)
    ax.text(8850, 6.95, '8,850 m limit', ha='center', color=warn, size=10)
    for x, name in [(9580, 'Missed'), (10450, 'Peak age')]:
        ax.text(x, 6.95, name, ha='right', color=gray, fontsize=10, weight='bold')
    for y, (saved, all_steps, date) in zip(range(6, -1, -1), rows, strict=True):
        tone = color if all_steps <= 8850 else warn
        ax.plot([saved, all_steps], [y, y], color=tone, lw=2.7, alpha=.65, zorder=2)
        ax.scatter(saved, y, s=88, color=paper, edgecolor=gray, lw=1.65, zorder=3)
        ax.scatter(all_steps, y, s=38 if all_steps == saved else 76, color=tone, lw=0, zorder=4)
        ax.text(9580, y, f'{all_steps-saved:,.0f} m', ha='right', va='center', color=tone, weight='bold', size=10)
        ax.text(10450, y, f'{abs(date):.0f} Ma', ha='right', va='center', color=ink, size=10)
    fig.text(.052, .908, 'How much height can a saved map miss?', color=ink, size=19, weight='bold')
    handles = [Line2D([], [], ls='', marker='o', ms=8, mfc=fill, mec=edge, mew=1.6, label=name)
               for fill, edge, name in [(paper, gray, 'Highest of 30 saved maps'),
                                        (color, color, 'Highest of 251 states'), (warn, warn, 'Exceeds limit')]]
    fig.legend(handles=handles, loc='center left', bbox_to_anchor=(.04, .827), ncol=3,
               columnspacing=1.5, handletextpad=.35, labelcolor=ink, fontsize=10, frameon=False)
    fig.text(.052, .09, 'Maximum finished elevation above sea level, metres', fontsize=10, color=ink, weight='bold')
    fig.text(.052, .042, 'Each run covers 250 million years. Worlds 1001–1006 use exact lakes. Free Earth uses coupled lake storage.',
             fontsize=9.5, color=gray)
    fig.savefig(out, dpi=135)
    plt.close(fig)


if __name__ == '__main__':
    rows = list(records(Path(sys.argv[1])))
    if '--chart' in sys.argv:
        chart(rows, OUTPUTS/'earth-motion-195/heights-between-saves.png')
