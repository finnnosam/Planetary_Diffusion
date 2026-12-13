"""Render only places where we have both seismic data and model columns."""
import matplotlib as mpl
mpl.use('Agg')
import matplotlib.pyplot as plt
import numpy as np

from planet_grid.fields import equirect_nodes
from planet_grid.sphere_graph import CubeSphere
from predict import OUT, REF
from score import matches, metrics, PRIMARY

INK = '#142f43'
MUTED = '#4c6778'
PAPER = '#fcfbf7'
LAND = '#deded7'
WATER = '#e6eff2'
REGIONS = [
    ('North America', 'USGS composite', (-175, -49, 21, 85)),
    ('Australia', 'USGS grid', (108, 157, -46, -8)),
    ('South America', 'Station compilation', (-85, -32, -57, 14)),
]


def main():
    g = CubeSphere(217)
    with np.load(OUT/'predictions.npz') as data, np.load(REF/'moho-independent-n217.npz') as obs:
        with np.load(OUT/'columns.npz') as extra:
            pred = {**data, **extra}
        groups = dict(matches(g, pred, obs))
    coast = pred['z'][equirect_nodes(g, 720)] > 0
    fig = plt.figure(figsize=(13.4, 12.7), facecolor=PAPER)
    fig.text(.044, .955, 'How thick is the crust beneath the same landscape?', size=23,
             weight='bold', color=INK)
    fig.text(.045, .925, 'Modern Earth   /   Ground to Moho, including sediment   /   One-degree cells with seismic coverage',
             color=MUTED, size=13)
    cmap = mpl.colors.LinearSegmentedColormap.from_list('crust',
        ['#fff1ae', '#e6b15b', '#b45f43', '#66324d', '#301f45'])
    error = mpl.colors.LinearSegmentedColormap.from_list('difference',
        ['#093d75', '#52a7ba', '#fffcf2', '#d38c59', '#8d272c'])
    y0 = [.682, .486, .290, .094]
    for y, title, lines in zip(y0, ['Seismic estimate', 'Zero support', 'Ocean estimate', 'Ocean fit error'],
            ['Held out of both\ncrust inversions', 'Surface fitted without\ndynamic topography',
             'Mantle support from\nseafloor elevations', 'Predicted thickness\nminus seismic estimate']):
        fig.text(.042, y+.116, title, color=INK, size=14, weight='bold')
        fig.text(.042, y+.070, lines, color=MUTED, size=11, linespacing=1.4)
    for j, (region, source, bounds) in enumerate(REGIONS):
        group = groups[PRIMARY[j]]
        x, width = [(.225, .286), (.526, .249), (.79, .189)][j]
        fig.text(x+width/2, .886, region, ha='center', color=INK, size=15, weight='bold')
        fig.text(x+width/2, .866, f"{source}  ·  {len(group['h']):,} cells", ha='center', color=MUTED, size=11)
        west, east, south, north = bounds
        lat = 89.5-group['cell']//360
        lon = group['cell']%360-179.5
        for i, (y, key) in enumerate(zip(y0, ('h', 'zero', 'ocean', 'error'))):
            ax = fig.add_axes([x, y+.014, width, .159])
            ax.imshow(coast, extent=(-180, 180, -90, 90), cmap=mpl.colors.ListedColormap([WATER, LAND]),
                      interpolation='nearest', vmin=0, vmax=1)
            values = group[key] if i < 3 else group['ocean']-group['h']
            style = dict(cmap=cmap, vmin=20, vmax=60) if i < 3 else dict(cmap=error, vmin=-12, vmax=12)
            if j == 2:
                artist = ax.scatter(lon, lat, c=values, s=11, linewidth=.2, edgecolors=INK, **style)
            else:
                a = np.full(180*360, np.nan)
                a[group['cell']] = values
                artist = ax.imshow(a.reshape(180, 360), extent=(-180, 180, -90, 90),
                                   interpolation='nearest', **style)
            ax.set(xlim=(west, east), ylim=(south, north), aspect=1/np.cos(np.radians((south+north)/2)))
            ax.set_axis_off()
            if i in (1, 2):
                s = metrics(group, key, group['z'] > 0)
                fig.text(x+width/2, y-.003, f"Mean absolute error   {s['mae']:.2f} km",
                         ha='center', size=11, color=INK)
            if j == 0 and i in (0, 3):
                left = .047 if i == 0 else .544
                title = 'Thickness  (km)' if i == 0 else 'Error  (km)     •     blue is too thin, red is too thick'
                fig.text(left, .059, title, size=11, color=INK, weight='bold')
                bar = fig.colorbar(artist, cax=fig.add_axes([left, .039, .403, .011]), orientation='horizontal',
                                   extend='both', ticks=[20, 30, 40, 50, 60] if i == 0 else [-12, -6, 0, 6, 12])
                bar.outline.set_visible(False)
                bar.ax.tick_params(colors=MUTED, labelsize=10, length=0)
    fig.savefig(OUT/'comparison.png', dpi=130)
    plt.close(fig)


if __name__ == '__main__':
    main()
