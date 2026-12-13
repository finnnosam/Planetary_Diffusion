"""Plot the causal contrasts and the small differences on committed maps."""
import json
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
from matplotlib.patches import Patch
import numpy as np
from paired import DATA, SEEDS
from scripts.earth_history import COLORS, projection, code

PAPER, INK, RUST, TEAL, GOLD = '#faf8f1', '#18364b', '#b94721', '#08786d', '#bf8733'


def label(x, y, title, size=11, bold=False, c=INK, align='left'):
    fig.text(x, y, title, color=c, fontsize=size, weight='bold' if bold else 'normal', ha=align)


def axes(x, title):
    label(x, .842, title, 13, True)
    ax = fig.add_axes([x, .633, .398, .187], facecolor=PAPER)
    ax.spines[:].set_visible(False)
    ax.grid(axis='x', color='#e0e0d6')
    ax.set_axisbelow(True)
    ax.tick_params(colors=INK, length=0, pad=6)
    return ax


if __name__ == '__main__':
    samples = json.loads((DATA/'summary.json').read_text())
    fig = plt.figure(figsize=(14, 11.8), facecolor=PAPER)
    label(.043, .947, 'Where extreme heights come from', 23, True)
    label(.043, .913, 'Ten million years of prescribed Earth motion and six mature generated worlds. Heights are measured before erosion unless marked.', 12)
    label(.043, .878, '1    Omit one step of deposits', 14, True, RUST)
    label(.55, .878, '2    Change how collisions share space', 14, True, TEAL)
    ax = axes(.092, 'Local peak height at the selected event, km')
    y = np.arange(6)
    for mode, color, offset in [('base', RUST, -.17), ('omit', TEAL, .17)]:
        v = [json.loads((DATA/f'event-{seed}-{mode}.json').read_text())['local']/1000 for seed in SEEDS[1:]]
        ax.barh(y+offset, v, height=.32, color=color)
    ax.set(yticks=y, yticklabels=SEEDS[1:], xticks=[0, 5, 10, 15, 20], ylim=(5.5, -.5))
    ax.axvline(8.85, color=INK, ls=':', lw=1)
    label(.092, .58, '●  Original', 11, True, RUST)
    label(.196, .58, '●  Previous step’s deposits omitted', 11, True, TEAL)
    ax = axes(.564, 'Reduction in total excess above 8,850 m, %')
    for mode, color, offset in [('local', GOLD, -.17), ('balanced', TEAL, .17)]:
        v = [100*(1-r[mode]['excess']/r['base']['excess']) for r in samples.values() if 'both' not in r]
        ax.barh(y+offset, v, height=.32, color=color)
    ax.set(yticks=y, yticklabels=SEEDS[1:], xticks=[0, 20, 40, 60, 80], ylim=(5.5, -.5))
    ax.axvline(25, color=INK, ls=':', lw=1)
    label(.564, .58, '●  Local sharing', 11, True, GOLD)
    label(.721, .58, '●  Reciprocal exchange', 11, True, TEAL)
    label(.043, .538, 'Earth at 13 Ma', 14, True)
    label(.043, .508, 'The peak within 450 km reached 98.6 km. Omitting the previous deposits left 98.5 km. Changing the plate merger alone left 2.0 km.', 11.5)
    label(.043, .457, 'Earth at 10 Ma after erosion', 14, True)
    mask, i, j = projection(320)
    palette = matplotlib.colors.to_rgba_array(COLORS)
    base = samples['0']['base']['excess']
    for n, (m, name) in enumerate([('base', 'Original'), ('balanced', 'Reciprocal exchange'),
                                    ('retain', 'Retained grids'), ('combined', 'Both changes')]):
        x = .018+.244*n
        cx = x+.116
        label(cx, .413, name, 12, True, align='center')
        with np.load(DATA/f'{m}-earth/10.npz') as f:
            z = f['z']
        im = np.zeros((*mask.shape, 4))
        im[mask] = palette[code(z[i, j])]
        ax = fig.add_axes([x, .254, .232, .151])
        ax.axis('off')
        ax.imshow(im, interpolation='nearest')
        r = samples['0'][m]
        label(cx, .227, f"{r['terrain']['10']['raw']['land_pct']:.1f}% land", 11, True, align='center')
        label(cx, .201, f"{100*(r['excess']/base-1):+.1f}% excess" if n else 'Reference run', 11, align='center')
    bands = ['≤ −4 km', '−4 to −2', '−2 to −0.2', 'Shelf', '0–200 m', '200–500', '0.5–1 km', '1–2', '2–4', '>4']
    fig.legend(handles=[Patch(color=c, label=k) for c, k in zip(COLORS, bands)], loc='center',
               bbox_to_anchor=(.5, .151), ncol=len(bands), handlelength=1, columnspacing=1, fontsize=10,
               frameon=False, labelcolor=INK)
    label(.043, .094, 'Left    Each world’s highest peak in steps 2–10, measured within 450 km. The dotted line marks 8,850 m. Omitting deposits removes mass.', 10)
    label(.043, .069, 'Right and maps    Excess is height above 8,850 m multiplied by cell area and summed across ten steps. The dotted target is 25%.', 10)
    label(.043, .044, 'Maps    Prescribed motion from Müller et al. (2019)  ·  Common 20 Ma starting state  ·  1° cells  ·  Independent of the generated worlds above', 10)
    fig.savefig(DATA/'comparison.png', dpi=120)
