"""Plot thermal thickness and sampling on the two mountain regions."""
import matplotlib as mpl
mpl.use('Agg')
import matplotlib.pyplot as plt
import numpy as np

from planet_grid.fields import equirect_nodes
from planet_grid.sphere_graph import CubeSphere
from measure import ROOT, REF, OUT, maps, matches


def main():
    g = CubeSphere(217)
    with np.load(ROOT/'thermal.npz') as f:
        fields = dict(f)
    with np.load(ROOT/'mean-placed.npz') as f:
        fields['averaged'] = f['thermal']
    fields['mapped'] = np.median(list(dict(maps(g)).values()), axis=0)
    land = fields['land']
    with np.load(OUT/'predictions.npz') as old:
        exact = land.copy()
        for name in ('random', 'zero', 'ocean'):
            exact &= abs(old[name+'_elevation']-fields['z']) <= 10
    with np.load(REF/'moho-independent-n217.npz') as obs:
        sample = dict(matches(g, dict(fields, land=exact), obs, ['placed', 'averaged']))
    keys = ('mapped', 'placed', 'averaged')
    col = ('Four-map median', 'Plate history', 'History across 20 ages')
    ink, muted = '#122f41', '#486277'
    fig = plt.figure(figsize=(12, 10.4), facecolor='#fcfbf8')
    fig.text(.045, .946, 'Where the model keeps too much cold lithosphere', size=21, color=ink, weight='bold')
    fig.text(.046, .906, 'Thermal thickness in km   /   Rings mark the highland cells compared at 2,250–2,750 m elevation',
             color=muted, size=12)
    idx = equirect_nodes(g, 720)
    colors = mpl.colors.LinearSegmentedColormap.from_list('lab', ['#812d47', '#dd643b', '#ffcd7c',
                                                                   '#f2eed1', '#63b6b0', '#266088', '#202857'])
    for j, (name, limits, bottom, height, label) in enumerate([
            ('usgs_na', (-126, -95, 30, 49), .60, .224, 'Western US'),
            ('sam_pts', (-90, -50, -39, 9), .184, .35, 'Andes')]):
        group = sample[name]
        m = (group['z'] > 2250) & (group['z'] <= 2750)
        cell = group['cell'][m]
        x, y = cell%360-179.5, 89.5-cell//360
        fig.text(.045, bottom+height+.006, label, size=13, weight='bold', color=ink)
        for i, key in enumerate(keys):
            left = .045+i*.31
            if not j:
                fig.text(left+.145, .862, col[i], size=13, weight='bold', ha='center', color=ink)
            ax = fig.add_axes([left, bottom, .29, height])
            ax.imshow((fields['z'] > 0)[idx], cmap=mpl.colors.ListedColormap(['#dfe9ed', '#d1d1ce']),
                      interpolation='nearest', extent=(-180, 180, -90, 90))
            image = ax.imshow(np.where(land, fields[key], np.nan)[idx], extent=(-180, 180, -90, 90),
                              interpolation='nearest', vmin=60, vmax=210, cmap=colors)
            for width, color in [(2, 'white'), (1, ink)]:
                ax.scatter(x, y, s=26, facecolors='none', linewidths=width, edgecolors=color)
            ax.set_xlim(*limits[:2])
            ax.set_ylim(*limits[2:])
            ax.set_aspect(1/np.cos(np.radians(np.mean(limits[2:]))))
            ax.set_axis_off()
    bar = fig.colorbar(image, cax=fig.add_axes([.21, .127, .58, .015]), orientation='horizontal',
                       ticks=[60, 90, 120, 150, 180, 210], extend='both')
    bar.outline.set_visible(False)
    bar.ax.tick_params(length=0, colors=muted)
    fig.text(.046, .125, 'Thinner', color='#812d47', size=12, weight='bold')
    fig.text(.947, .125, 'Thicker', color='#202857', size=12, weight='bold', ha='right')
    fig.text(.046, .061, 'Western US highlands average 174 km after replay and 150 km across starting ages. Individual maps give 75–101 km.',
             size=11, color=ink)
    fig.text(.046, .032, 'The Andes average 151 km and 155 km respectively. The four Hoggard et al. (2020) maps give 107–186 km.',
             size=11, color=ink)
    fig.savefig(ROOT/'thermal.png', dpi=115)


if __name__ == '__main__':
    main()
