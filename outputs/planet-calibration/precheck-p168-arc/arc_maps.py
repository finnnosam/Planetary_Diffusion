"""Pass either sweep for maps, development then confirmation for the chart."""
import json
from pathlib import Path
import sys
import numpy as np

sys.path.insert(0, str(Path(__file__).resolve().parent.parent/'precheck-p164-shore'))
from atlas import plate, projection, Geo, CubeSphere, INK, PAPER, plt
from planet_grid.paths import OUTPUTS
from planet_earth.reference import ice_mask

ARMS = ('arc_load_rule-reset', 'arc_load_rule-carry')
LABELS = ('Reset load', 'Retain load')


def geography(sweep):
    return json.loads((sweep/'reviews/geography.json').read_text())


def maps(sweep):
    g = CubeSphere(217)
    geo = Geo(g)
    idx = projection(g)
    scores = geography(sweep)
    seeds = sorted(scores[ARMS[0]])
    rows, changes = [], []
    for name in seeds:
        row = []
        for arm, label in zip(ARMS, LABELS):
            with np.load(sweep/arm/name/'snapshots/t+0000.0.npz') as d:
                row.append((d['elevation_m'], geo, f'{name[4:]}    /    {label}'))
        rows.append(row)
        a, b = [scores[arm][name]['window']['islands'] for arm in ARMS]
        changes.append(b-a)
    plate(rows, 'Following the load as island arcs grow', sweep/'reviews/shorelines.png', idx)
    if seeds[0] == 'seed1001':
        typical = np.argmin(abs(np.asarray(changes)-np.median(changes)))
        with np.load(OUTPUTS/'planet-reference/earth-n217.npz') as d:
            earth = d['elevation_m'], Geo(g, ~ice_mask(g)), 'Earth    /    ETOPO'
        plate([[earth, *rows[typical]]], 'Island arcs on a common height scale', sweep/'reviews/example.png', idx)


def chart(first, second):
    colors = ['#b65436', '#007666']
    sets = [geography(folder) for folder in (first, second)]
    fig = plt.figure(figsize=(12, 7), facecolor=PAPER)
    fig.text(.052, .922, 'What happens when a growing arc keeps its load?', weight='bold', fontsize=20, color=INK)
    fig.text(.052, .867, 'Lines pair the same starting world. Dashed lines show Earth at the same resolution.',
             fontsize=11, color=INK)
    for i, (key, label) in enumerate([('islands', 'Single-cell islands'),
                                      ('crossings', 'Shore crossings / million km²'),
                                      ('lowflat4', 'Low, flat interior  ·  % of land')]):
        ax = fig.add_axes([.083+i*.312, .19, .256, .57], facecolor=PAPER)
        ax.axvline(sets[0]['earth'][key], ls='--', color='#586c7b', lw=1)
        ax.axhspan(5.5, 11.5, color='#e9ede8')
        names = []
        for dataset in sets:
            for name in sorted(dataset[ARMS[0]]):
                y = len(names)
                names.append(name[4:])
                a, b = [dataset[arm][name]['window'][key] for arm in ARMS]
                ax.plot([a, b], [y, y], lw=1.9, color='#92a5ad')
                ax.scatter([a, b], [y, y], s=[60, 44], color=colors, zorder=3, edgecolor=PAPER, lw=.65)
        ax.set_title(label, color=INK, fontsize=11, weight='bold', pad=15)
        ax.set_ylim(11.55, -.55)
        ax.set_yticks(range(12), names)
        ax.tick_params(length=0, colors=INK, labelsize=9, pad=6)
        ax.spines[:].set_visible(False)
    for i, (c, title) in enumerate(zip(colors, LABELS)):
        fig.text(.09+i*.18, .077, '●', color=c, fontsize=14)
        fig.text(.11+i*.18, .08, title, color=INK, fontsize=10)
    fig.text(.53, .08, 'Shaded rows show confirmation worlds.', color=INK, fontsize=10)
    fig.text(.09, .031, 'Raw geography   /   46 km grid   /   Mean of nine maps over the final 40 Myr',
             fontsize=9, color=INK)
    fig.savefig(second/'reviews/paired.png', dpi=150)
    plt.close(fig)


if __name__ == '__main__':
    if len(sys.argv) == 2:
        maps(Path(sys.argv[1]))
    else:
        chart(*map(Path, sys.argv[1:]))
