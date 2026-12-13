"""Follow 0–200 m land in the short Earth replay, in the original plate frame."""
import json

import numpy as np

from planet_grid.fields import equirect_nodes, nearest_nodes
from planet_grid.sphere_graph import CubeSphere
from planet_reviews.geography import marine_surface, wmedian
from scripts.earth_history import projection
from scripts.earth_relief import coast_label


def low(z):
    return (z > 0) & (z <= 200)


def transitions(area, continent, matched, start, end):
    """Start-area weights in km². End heights have already been sampled on the paths."""
    initial = continent & low(start)
    final = matched & low(end)
    paired = matched & (start > 0) & (end > 0)
    masks = dict(flooded=initial & matched & (end <= 0), stayed=initial & final,
                 rose=initial & matched & (end > 200), unmatched=initial & ~matched,
                 emerged=final & (start <= 0), lowered=final & (start > 200))
    stats = {k: area[m].sum()/1e6 for k, m in masks.items()}
    stats.update(initial=area[initial].sum()/1e6, final_matched=area[final].sum()/1e6,
                 paired_dry=area[paired].sum()/1e6)
    medians = [wmedian(z[paired], area[paired]) if paired.any() else None for z in (start, end)]
    codes = np.zeros(len(area), np.uint8)
    codes[start > 0] = 1
    for i, key in enumerate(('flooded', 'stayed', 'rose', 'unmatched'), 2):
        codes[masks[key]] = i
    return dict(area_km2=stats, paired_median_m=medians), codes


class LowlandPaths:
    """Sample original centres at cumulative rotations, without accumulating rounding drift."""

    def __init__(self, sim):
        self.owner = sim.owner.copy()
        self.continent = sim.world['cont'].copy()
        self.matched = self.continent.copy()
        self.start = sim.state()['elevation_m'].copy()
        self.index = np.arange(sim.g.size)

    def advance(self, sim):
        retained = np.zeros_like(self.matched)
        for pl in sim.plates:
            i = np.flatnonzero(self.matched & (self.owner == pl.id))
            if i.size:
                j = nearest_nodes(sim.g, sim.g.xyz[i]@pl.Q.T)
                self.index[i] = j
                retained[i] = (sim.owner[j] == pl.id) & sim.world['cont'][j]
        self.matched &= retained

    def finish(self, sim, folder, name):
        g = sim.g
        stats, maps = {}, {}
        start, end = self.start, sim.state()['elevation_m']
        for mode in ('raw', 'marine'):
            if mode == 'marine':
                start, end = (marine_surface(z, g)[0] for z in (start, end))
            stats[mode], maps[mode] = transitions(g.area, self.continent, self.matched, start, end[self.index])
        np.savez_compressed(folder/f'{name}-lowlands.npz', n=g.n, **maps)
        return stats


def poster(out):
    """Plot the fate of starting lowlands at their original locations."""
    import matplotlib
    matplotlib.use('Agg')
    import matplotlib.pyplot as plt
    from matplotlib.patches import Patch

    info = json.loads((out/'replay.json').read_text())
    initial = json.loads((out/'initial.json').read_text())
    ink = '#17344b'
    fig = plt.figure(figsize=(14, 8), facecolor='#f8f6ef')
    colors = ['#dae5ec', '#b9b7a7', '#1266a1', '#268054', '#d8611f', '#703677']
    labels = ['Water', 'Other land', 'Flooded', 'Still low', 'Above 200 m', 'Unmatched']
    palette = matplotlib.colors.to_rgba_array(colors)

    def label(x, y, text, size=11, bold=False, align='center'):
        fig.text(x, y, text, color=ink, va='center', ha=align, size=size, weight='bold' if bold else 'normal')

    label(.035, .945, 'Where did the lowlands go?', 23, True, 'left')
    coast = coast_label(initial.get('coast_fit'))
    slabs = 'Inherited slabs' if initial.get('inherited_slabs') else 'No inherited slabs'
    if initial.get('slabs_only'):
        slabs = 'Slabs only'
    if initial.get('mean_start'):
        slabs = 'Mean background at start'
    label(.965, .945, f'{coast}   /   {slabs}', 12, True, 'right')
    label(.035, .889, 'Continental land 0–200 m above sea at 250 Ma, coloured by its fate after ten million years.',
          13, False, 'left')
    mask, i, j = projection(520, rows=720)
    with np.load(out/'free-lowlands.npz') as f:
        index = equirect_nodes(CubeSphere(int(f['n'])), 720)[i, j]
    for x, key in ((.265, 'free'), (.735, 'prescribed')):
        label(x, .824, key.title()+' motion', 16, True)
        ax = fig.add_axes([x-.224, .396, .448, .395])
        ax.axis('off')
        image = np.zeros((*mask.shape, 4))
        with np.load(out/f'{key}-lowlands.npz') as f:
            image[mask] = palette[f['raw'][index]]
        ax.imshow(image, interpolation='nearest')
        report = info[key]['lowlands']['raw']
        a = report['area_km2']
        for col, k in enumerate(('flooded', 'stayed', 'rose', 'unmatched')):
            cx = x+(col-1.5)*.108
            label(cx, .286, labels[col+2], 11)
            pct = f"{100*a[k]/a['initial']:.1f}%" if a['initial'] else '—'
            label(cx, .247, pct, 16, True)
        label(x, .183, f"New lowlands   /   {a['emerged']/1e6:.1f} million km² emerged"
              f"   ·   {a['lowered']/1e6:.1f} million km² fell from above 200 m", 10)
        a0, a1 = report['paired_median_m']
        if a0 is not None:
            label(x, .139, f'Median on land dry at both dates   {a0:.0f} → {a1:.0f} m', 12, True)
    fig.legend(handles=[Patch(color=c, label=s) for c, s in zip(colors, labels, strict=True)],
               loc='center', bbox_to_anchor=(.5, .35), ncol=6, frameon=False, labelcolor=ink, fontsize=11)
    label(.5, .076, 'Each sample follows its plate. A change of plate or crust type ends the track. Areas use the starting grid and each date’s solved sea level.', 10)
    label(.5, .036, '250 Ma relief from Scotese & Wright (2018) PALEOMAP, regridded under CC BY 4.0   /   Initial plates from Müller et al. (2019)', 10)
    fig.savefig(out/'lowlands.png', dpi=120)
    plt.close(fig)
