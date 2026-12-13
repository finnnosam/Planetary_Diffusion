"""Summary of the slab reference and incoming age checks in passes 188–190."""
import matplotlib as mpl
mpl.use('Agg')
import matplotlib.pyplot as plt
import numpy as np
from parcel import OUT, PROFILES
from depths import OUT as DEPTH

PAPER, INK, MUTED = '#faf9f5', '#162f41', '#4c6574'
TEAL, ORANGE = '#007566', '#b34921'


def style(ax, title, x, y):
    ax.set_facecolor(PAPER)
    ax.spines[:].set_visible(False)
    ax.grid(axis='y', color='#d7deda', lw=.8)
    ax.set_axisbelow(True)
    ax.tick_params(colors=MUTED, length=0, pad=5)
    ax.set_title(title, size=14, weight='bold', color=INK, loc='left', pad=11)
    ax.set_xlabel(x, color=INK, labelpad=7)
    ax.set_ylabel(y, color=INK, labelpad=8)


def main():
    fig, axes = plt.subplots(2, 2, figsize=(12.4, 9.4), facecolor=PAPER)
    fig.subplots_adjust(left=.087, right=.965, top=.818, bottom=.134, hspace=.65, wspace=.245)
    fig.text(.043, .94, 'Where the slab flattens', weight='bold', color=INK, size=22)
    fig.text(.044, .90, 'Andean depth profiles diverge inland. A younger oceanic plate does not consistently travel farther before sinking.',
             size=11.5, color=MUTED)
    with np.load(DEPTH/'columns.npz') as f:
        a, w, data, d = (f[k] for k in ('mapped', 'w', 'data', 'd'))
        for i, name in enumerate(['Depth of the slab surface', 'Dip of the slab surface']):
            ax = axes[0, i]
            style(ax, name, 'Distance inland from trench (km)', ['Depth (km)', 'Dip (degrees)'][i])
            for region, label, color in [(a, 'Inside mapped slabs', TEAL), (~a, 'Outside', ORANGE)]:
                points = []
                for lo in range(0, 600, 100):
                    keep = np.isfinite(data).all(1) & region & (d >= lo) & (d < lo+100)
                    points.append(np.average(data[keep, i], weights=w[keep]))
                ax.plot(np.arange(50, 600, 100), points, color=color, marker='o', lw=2.5, label=label)
            ax.set(xlim=(0, 600), ylim=(260, 0) if not i else (0, 41))
            ax.legend(loc='lower left' if not i else 'upper left', frameon=False, labelcolor=INK)
    for i, (key, name) in enumerate([('sam', 'Nazca'), ('cam', 'Cocos')]):
        ax = axes[1, i]
        with np.load(PROFILES/f'{key}.npz') as p, np.load(PROFILES/f'{key}-reach.npz') as r, \
                np.load(OUT/f'{key}.npz') as m:
            reach = r['reach']
            n = np.sum(np.isfinite(reach) & np.isfinite(m['entry'][:, 0]))
            style(ax, f'{name}   /   {n} paired profiles', 'Plate age (Myr)', 'Distance to 100 km depth (km)')
            ax.set(xlim=(0, 70 if not i else 30), ylim=(0, 620))
            sel = np.isfinite(reach) & np.isfinite(m['entry'][:, 0])
            ax.scatter(p['age'][sel], reach[sel], marker='o', edgecolor='#788b98', facecolor='none',
                       s=38, label='Offshore today')
            ax.scatter(m['entry'][sel, 0], reach[sel], color='#304e85', s=23, alpha=.8, label='Reconstructed entry')
            ax.legend(loc='lower left', ncol=2, frameon=False, labelcolor=INK)
    fig.text(.044, .054, 'Top   Area means in 100 km bands, sampled locations only. Bottom   Each pair uses the same trench step. Missing profiles are omitted.',
             size=10, color=MUTED)
    fig.text(.044, .029, 'USGS Slab2 (2018)   /   Müller et al. (2019) v2   /   PB2002   /   Seton et al. (2020)     •     Passes 188–190',
             size=10, color=MUTED)
    fig.savefig(OUT/'profiles.png', dpi=115)


if __name__ == '__main__':
    main()
