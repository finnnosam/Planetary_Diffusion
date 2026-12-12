"""Journal 228. Pass a sweep for its endpoint atlas, both for the paired chart."""
import json
from pathlib import Path
import sys
import numpy as np

sys.path.insert(0, str(Path(__file__).parent.parent/'precheck-p164-shore'))
from atlas import plate, projection, Geo, CubeSphere, INK, PAPER, plt

ARMS = ['mantle_water_rule-lagged', 'mantle_water_rule-continuous']


def atlas(sweep):
    g = CubeSphere(217)
    geo = Geo(g)
    rows = []
    for seed in sorted((sweep/ARMS[0]).glob('seed[0-9]*')):
        row = []
        for arm, label in zip(ARMS, ['Lagged', 'Continuous']):
            path = sweep/arm/seed.name/'snapshots/t+0000.0.npz'
            with np.load(path) as d:
                row.append((d['elevation_m'], geo, f'{seed.name[4:]}    /    {label}'))
        rows.append(row)
    plate(rows, 'Mantle motion and the shoreline', sweep/'reviews'/'shorelines.png', projection(g))


def chart(first, second):
    colors = ['#a55039', '#007365']
    sets = [json.loads((folder/'reviews/geography.json').read_text()) for folder in (first, second)]
    fig = plt.figure(figsize=(11, 7), facecolor=PAPER)
    fig.text(.05, .93, 'What changed across twelve worlds?', weight='bold', fontsize=20, color=INK)
    fig.text(.05, .876, 'Each line joins two runs from the same starting seed. The dashed reference is Earth on the same grid.',
             fontsize=11, color=INK)
    for i, (key, label) in enumerate([('crossings', 'Shore crossings / million km²'),
                                      ('lowflat4', 'Low, flat interior  ·  % of land'),
                                      ('low_far300', 'Below 200 m  ·  % of inland land')]):
        ax = fig.add_axes([.08+i*.32, .18, .245, .59], facecolor=PAPER)
        earth = sets[0]['earth'][key]
        ax.axvline(earth, ls='--', color='#586c7b', lw=1)
        ax.axhspan(5.5, 11.5, color='#e9ede8')
        names = []
        for j, dataset in enumerate(sets):
            for name in sorted(dataset[ARMS[0]]):
                y = len(names)
                names.append(name[4:])
                a, b = [dataset[arm][name]['window'][key] for arm in ARMS]
                ax.plot([a, b], [y, y], lw=1.9, color='#92a5ad')
                ax.scatter([a, b], [y, y], s=[58, 47], color=colors, zorder=3, edgecolor=PAPER, lw=.7)
        ax.set_title(label, color=INK, fontsize=11, weight='bold', pad=15)
        ax.set_ylim(11.55, -.55)
        ax.set_yticks(range(12), names)
        ax.tick_params(length=0, colors=INK, labelsize=9, pad=6)
        ax.spines[:].set_visible(False)
    for i, (c, title) in enumerate(zip(colors, ['Lagged water load', 'Continuous water load'])):
        fig.text(.092+i*.252, .071, '●', color=c, fontsize=14)
        fig.text(.115+i*.252, .073, title, color=INK, fontsize=10)
    fig.text(.59, .074, 'Shaded rows show confirmation worlds.', color=INK, fontsize=10)
    fig.text(.09, .025, 'Raw geography   /   46 km cells   /   Final 40 Myr   /   Inland means at least 300 km from water',
             fontsize=9, color=INK)
    fig.savefig(second/'reviews'/'paired.png', dpi=150)
    plt.close(fig)


if __name__ == '__main__':
    if len(sys.argv) == 2:
        atlas(Path(sys.argv[1]))
    else:
        chart(*map(Path, sys.argv[1:]))
