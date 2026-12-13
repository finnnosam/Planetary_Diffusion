"""Pass 174. The first forty million years of prescribed motion."""
import json

import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
from matplotlib.patches import Patch
import numpy as np

from scripts.earth_history import COLORS, projection, code, read_earth
from earth_trace import ROOT, OUT
from long import LONG
from residual import NAMES, DATES


def plot():
    paper, ink = '#f7f5ee', '#17344b'
    palette = matplotlib.colors.to_rgba_array(COLORS)
    mask, i, j = projection(400)
    earth = json.loads((ROOT/'comparison/metrics.json').read_text())['terrain']['1']
    rows = {k: json.loads((OUT/f'{k}.json').read_text())['series'] for k in NAMES}
    cases = [('Earth', 'Reconstructed Earth', ink), ('inherited', 'Changing background', '#b34a24'),
             ('held', 'Fixed background', '#795595'), ('slabs', 'Slabs only', '#00766b')]
    fig = plt.figure(figsize=(16, 9), facecolor=paper)
    def text(x, y, s, size=12, color=ink, bold=False, center=False):
        fig.text(x, y, s, fontsize=size, color=color, weight='bold' if bold else 'normal',
                 ha='center' if center else 'left')
    text(.04, .92, 'The first 40 million years after Earth Start', 25, bold=True)
    text(.04, .875, 'All simulations follow reconstructed plate motions and inherit older slabs. '
         'Only the background mantle treatment changes. The slab-only start has its own crust fit.')
    for n, (key, title) in enumerate([('median_m', 'Median land height (m)'), ('land_pct', 'Land area (% of globe)')]):
        ax = fig.add_axes([.073+n*.48, .51, .398, .275], facecolor=paper)
        ax.set_title(title, loc='left', color=ink, weight='bold', fontsize=14, pad=12)
        for name, _, color in cases:
            source = rows.get(name)
            t = list(range(250,209,-1)) if source else [250, *DATES]
            v = [(source[str(a)] if source else earth[str(a)][0])['raw'][key] for a in t]
            ax.plot(t, v, color=color, linewidth=2.6, marker=None if source else 'o', zorder=3)
        ax.set_xlim(251,209)
        ax.set_xticks([250,*DATES], [f'{t} Ma' for t in (250,*DATES)])
        ax.grid(axis='y', color='#d7d9cd')
        ax.spines[:].set_visible(False)
        ax.tick_params(colors=ink, length=0, labelsize=12, pad=7)
    text(.04, .406, 'At 210 Ma', 15, bold=True)
    for n, (name, title, color) in enumerate(cases):
        x = .152+n*.232
        if name=='Earth':
            z = read_earth(210)
            r = earth['210'][0]['raw']
        else:
            with np.load(OUT/f'{name}.npz') as data:
                z = data['210']
            r = rows[name]['210']['raw']
        text(x, .355, title, 14, color, True, True)
        image = np.zeros((*mask.shape, 4))
        image[mask] = palette[code(z[i,j])]
        ax = fig.add_axes([x-.11, .14, .22, .205])
        ax.imshow(image, interpolation='nearest')
        ax.axis('off')
        text(x, .119, f"{r['land_pct']:.1f}% land    /    Median {r['median_m']:.0f} m", 12, ink, False, True)
    bands = ['â‰¤ âˆ’4 km', 'âˆ’4 to âˆ’2', 'âˆ’2 to âˆ’0.2', 'Shelf', '0â€“200 m', '200â€“500', '0.5â€“1 km', '1â€“2', '2â€“4', '>4 km']
    fig.legend(handles=[Patch(color=c, label=k) for c, k in zip(COLORS, bands)], loc='center',
               bbox_to_anchor=(.5, .072), ncol=10, handlelength=1, columnspacing=1, fontsize=11,
               frameon=False, labelcolor=ink)
    text(.5, .02, 'PALEOMAP Â· Scotese & Wright (2018) Â· CC BY 4.0 Â· 1Â° cells   /   '
         'MÃ¼ller et al. (2019, 2022) Â· Rigid motion approximation and inherited slabs', 10, ink, False, True)
    fig.savefig(LONG/'early.png', dpi=100)
    plt.close(fig)


if __name__ == '__main__':
    plot()
