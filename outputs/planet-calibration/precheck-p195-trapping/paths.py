"""Paired time series from the Earth Motion reports for two lake rules."""
import json
from pathlib import Path
import sys

import matplotlib as mpl
mpl.use('Agg')
import matplotlib.pyplot as plt
import numpy as np
from matplotlib.lines import Line2D


def chart(paths, reading):
    old, new = [json.loads((p/'metrics.json').read_text()) for p in paths]
    assert old['changes'] == {} and new['changes'] == {'lake_fill_rule': 'coupled'}
    for data in (old, new):
        assert data['coverage']['complete_host_search']
    a, b = (q['terrain']['1'] for q in (old, new))
    assert set(a) == set(b) and all(a[t][0] == b[t][0] for t in a)
    dates = np.array(sorted(map(int, a), reverse=True))
    score = (dates < 250) & (dates % 10 == 0)
    late = dates <= 40
    assert sum(score) == 25 and sum(late) == 9

    paper, ink, grid = '#FCFBF7', '#172F3C', '#D7DFDD'
    colors = ['#667779', '#00528A', '#C14E18']
    names = ['Reconstructed Earth', 'Lake trapping after incision', 'Lake trapping included during incision']
    fig, axes = plt.subplots(2, 2, figsize=(12.6, 8.4), sharex=True, sharey='row')
    fig.subplots_adjust(left=.095, right=.966, top=.747, bottom=.17, wspace=.105, hspace=.42)
    fig.patch.set_facecolor(paper)
    fig.text(.055, .934, 'How much does plate motion affect the response to lake trapping?',
             fontsize=19, weight='bold', color=ink)
    basis = 'Raw elevations' if reading == 'raw' else 'Marine elevations with enclosed basins filled to their spill levels'
    fig.text(.056, .888, basis+' on the same 1° grid. Both simulations start from the same 250 Ma crust.',
             fontsize=11.5, color=ink)
    legend = [Line2D([], [], color=color, lw=2.6, ls='--' if not i else '-') for i, color in enumerate(colors)]
    fig.legend(legend, names, ncol=3, frameon=False, loc='upper left', bbox_to_anchor=(.049, .87),
               fontsize=10.5, labelcolor=ink, columnspacing=2.5)

    for col, (arm, label) in enumerate([('free', 'Free motion'), ('prescribed', 'Prescribed motion')]):
        axes[0, col].set_title(label, color=ink, weight='bold', fontsize=14, loc='left', pad=12)
        for row, (k, unit) in enumerate([('median_m', 'Median land elevation (m)'), ('land_pct', 'Dry land (% of Earth)')]):
            ax = axes[row, col]
            ax.set_facecolor(paper)
            ax.set_axisbelow(True)
            ax.grid(axis='y', color=grid, linewidth=.8)
            ax.axvspan(40, 0, color='#E2EDE6', zorder=0)
            ax.tick_params(length=0, pad=6, labelsize=9, labelcolor=ink)
            for side in ('top', 'right', 'left'):
                ax.spines[side].set_visible(False)
            ax.spines['bottom'].set_color(grid)
            ax.set_xlim(250, 0)
            ax.set_xticks([250, 200, 150, 100, 50, 0])
            if not col:
                ax.set_ylabel(unit, color=ink, fontsize=11, labelpad=10)
            if row:
                ax.set_xlabel('Million years ago', color=ink, fontsize=10, labelpad=5)
            values = []
            for i, (data, n) in enumerate([(a, 0), (a, col+1), (b, col+1)]):
                y = np.array([data[str(t)][n][reading][k] for t in dates])
                values.append(y)
                ax.plot(dates, y, color=colors[i], lw=1.95, ls='--' if not i else '-', zorder=3+i)
            if row == 0:
                err = [np.abs(y-values[0])[score].mean() for y in values[1:]]
                np.testing.assert_allclose(err, [d['scores']['1'][reading][arm][k] for d in (old, new)])
                text = 'Mean absolute error     '+f'{err[0]:.1f} m  →  {err[1]:.1f} m'
            else:
                means = [y[late].mean() for y in values]
                text = f'Last 40 Myr     {means[1]:.1f}%  →  {means[2]:.1f}%     ·     Earth {means[0]:.1f}%'
            ax.text(0, 1.033 if row else -.143, text, transform=ax.transAxes, fontsize=10.2, color=ink)
    fig.text(.055, .059, 'Arrows compare the two lake rules within a motion model. Height errors use 25 dates at 10 Myr intervals.',
             fontsize=10, color=ink)
    fig.text(.055, .030, 'Green shading marks nine late maps. The experimental free run reached 9,040 m at 1 Ma, above the 8,850 m limit.',
             fontsize=10, color=ink)
    save = paths[-1].parent/f'lake-motion-{reading}.png'
    fig.savefig(save, dpi=150)
    plt.close(fig)
    print(save)


if __name__ == '__main__':
    for reading in ('raw', 'marine'):
        chart(list(map(Path, sys.argv[1:])), reading)
