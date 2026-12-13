"""Show the sampled areas and the limits of using a trench as a heating proxy."""
import matplotlib as mpl
mpl.use('Agg')
import matplotlib.pyplot as plt
from matplotlib.patches import Patch
import numpy as np

from planet_grid.fields import equirect_nodes
from planet_grid.sphere_graph import CubeSphere
from belts import OUT, ROOT
from exposure import exact, world
from measure import maps
from predict import REF
from score import matches


def main():
    g = CubeSphere(217)
    with np.load(ROOT/'thermal.npz') as f:
        z, land, c = f['z'], f['land'], f['cont']
    with np.load(REF/'moho-independent-n217.npz') as obs:
        group = next(matches(g, dict(z=z, land=exact()), obs, []))[1]
    cell = group['cell'][(group['z'] > 2250) & (group['z'] <= 2750)]
    x, y = cell%360-179.5, 89.5-cell//360
    nodes = equirect_nodes(g, 720)
    paper, ink, muted = '#fcfbf7', '#152f40', '#516574'
    water, dry, old, young = '#dfe9ed', '#e2dfd6', '#605596', '#d86634'
    fig = plt.figure(figsize=(13.4, 9.8), facecolor=paper)
    fig.text(.048, .946, 'How far inland did magmatism reach?', size=22, weight='bold', color=ink)
    fig.text(.049, .910, 'Western North America   /   Rings mark 23 highland cells matched to the Andes by elevation',
             size=13, color=muted)

    def panel(ax, small=False):
        ax.imshow((z > 0)[nodes], cmap=mpl.colors.ListedColormap([water, dry]), extent=(-180, 180, -90, 90),
                  interpolation='nearest')
        ax.set(xlim=(-126, -100), ylim=(30, 49), aspect=1/np.cos(np.radians(39.5)))
        ax.set_axis_off()
        for lw, color in [(2., 'white'), (.9, ink)]:
            ax.scatter(x, y, s=19 if small else 48, facecolors='none', linewidth=lw,
                       edgecolors=color, zorder=3)

    for i, (file, key, title) in enumerate([
            ('events', 'belt', 'Reconstructed arc belt'),
            ('slab-events', 'reset', 'Laramide flat slab at 49 Ma'),
            ('dated-events', 'isotope', 'Dated igneous rocks')]):
        with np.load(OUT/(file+'.npz')) as f:
            history = f[key]
        mask = world(c, history.any(0).astype(int)+history[:66].any(0))
        ax = fig.add_axes([.046+.31*i, .510, .29, .345])
        panel(ax, True)
        ax.imshow(np.where((mask > 0) & land, mask, np.nan)[nodes], cmap=mpl.colors.ListedColormap([old, young]),
                  extent=(-180, 180, -90, 90), interpolation='nearest', vmin=1, vmax=2)
        ax.set_title(title, color=ink, size=14, weight='bold', pad=9)
    fig.legend(handles=[Patch(color=young, label='Within 66 Myr'), Patch(color=old, label='Only 66–250 Ma'),
                        Patch(color=dry, label='No exposure or no sample recorded')],
               loc='center', bbox_to_anchor=(.5, .48), ncol=3, frameon=False, fontsize=11, labelcolor=ink)
    fig.text(.048, .426, 'Thermal lithosphere thickness today', size=16, weight='bold', color=ink)
    lab = np.median(list(dict(maps(g)).values()), axis=0)
    palette = mpl.colors.LinearSegmentedColormap.from_list('lab', ['#812d47', '#dd643b', '#ffcd7c',
                                                                   '#f2eed1', '#63b6b0', '#266088', '#202857'])
    for i, (key, title) in enumerate([('', 'Four-map median'), ('arc', 'Arc heating'),
                                      ('slab', 'Arc + slab footprint'), ('isotope', 'Dated sites alone')]):
        if key:
            with np.load(OUT/(key+'.npz')) as f:
                lab = f['thermal']
        ax = fig.add_axes([.046+.231*i, .149, .215, .220])
        panel(ax, True)
        im = ax.imshow(np.where(land, lab, np.nan)[nodes], extent=(-180, 180, -90, 90), interpolation='nearest',
                       vmin=60, vmax=210, cmap=palette)
        ax.set_title(title, weight='bold', size=12, color=ink, pad=7)
    bar = fig.colorbar(im, cax=fig.add_axes([.21, .108, .58, .012]), orientation='horizontal',
                       ticks=[60, 90, 120, 150, 180, 210], extend='both')
    bar.outline.set_visible(False)
    bar.ax.tick_params(length=0, colors=muted)
    fig.text(.048, .105, 'Thinner (km)', color='#812d47', weight='bold', size=11)
    fig.text(.951, .105, 'Thicker (km)', color='#202857', weight='bold', ha='right', size=11)
    fig.text(.048, .047, 'The flat slab test resets ages across its footprint at 48 Ma. Neither the mapped outline nor the rock dates establish heating depth.',
             size=11, color=ink)
    fig.text(.048, .022, 'Müller et al. (2019)   /   NAVDAT 2007 snapshot, K–Ar, Ar–Ar and U–Pb entries   /   Hoggard et al. (2020)',
             size=10, color=muted)
    fig.savefig(OUT/'western.png', dpi=112)


if __name__ == '__main__':
    main()
