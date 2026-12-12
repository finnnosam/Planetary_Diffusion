"""Create a common-scale endpoint comparison from the Displaced Water Sweep. Run from repo root.

python outputs/planet-calibration/precheck-p164-shore/atlas.py <sweep directory>
"""
import argparse
from pathlib import Path

import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
from matplotlib.patches import Patch
import numpy as np

from planet_earth.reference import ice_mask
from planet_grid.fields import nearest_nodes
from planet_grid.paths import OUTPUTS
from planet_grid.sphere_graph import CubeSphere
from planet_reviews.geography import Geo

INK = '#19334a'
PAPER = '#f8f7f2'
BANDS = [-200, 0, 200, 500, 1000, 2000, 4000]
COLORS = ['#133451', '#4c99ae', '#96d893', '#55a774', '#dcce97', '#d89a5c', '#b74e37', '#fbe9ea']
LABELS = ['Deep water', 'Water to 200 m', '0–200 m', '200–500 m', '0.5–1 km', '1–2 km', '2–4 km', '≥ 4 km']


def projection(g, h=540):
    """Inverse Mollweide, centred on the same meridian for every planet, with categorical sampling."""
    x, y = np.meshgrid((np.arange(2*h)+.5)/h-1, 1-(np.arange(h)+.5)*2/h)
    inside = x*x+y*y <= 1
    theta = np.arcsin(y[inside])
    lon = np.pi*x[inside]/np.cos(theta)
    s = (2*theta+np.sin(2*theta))/np.pi
    c = np.sqrt(1-s*s)
    return inside, nearest_nodes(g, np.column_stack((c*np.cos(lon), c*np.sin(lon), s)))


def paint(ax, z, geo, name, index):
    mask, ix = index
    category = np.searchsorted(BANDS, z, side='right')
    category[z == 0] = 1
    rgb = matplotlib.colors.to_rgba_array(COLORS+['#c3cbd1'])
    img = np.zeros((*mask.shape, 4))
    img[mask] = rgb[np.where(geo.valid[ix], category[ix], len(COLORS))]
    ax.imshow(img, interpolation='nearest')
    ax.axis('off')
    m = geo.measures(z)
    ax.set_title(name, fontsize=12, color=INK, loc='left', weight='bold', pad=4)
    caption = (f"{m['islands']} single-cell islands      {m['low_far300']:.1f}% low inland      "
               f"{m['high2']:.1f}% above 2 km")
    ax.text(.5, -.065, caption, transform=ax.transAxes, ha='center', fontsize=10, color=INK)


def plate(rows, title, filename, index):
    n, cols = len(rows), len(rows[0])
    w = 7*cols+.6
    h = 4.35*n+2.05
    fig = plt.figure(figsize=(w, h), facecolor=PAPER)
    fig.text(.4/w, 1-.48/h, title, color=INK, fontsize=19, weight='bold')
    fig.text(.4/w, 1-.81/h, 'Present day   /   46 km grid   /   Equal-area projection   /   Raw elevation relative to sea level',
             fontsize=10, color=INK)
    for i, row in enumerate(rows):
        for j, args in enumerate(row):
            ax = fig.add_axes([(.4+7*j)/w, 1-(4.7+4.35*i)/h, 6.75/w, 3.375/h])
            paint(ax, *args, index=index)
    handles = [Patch(color=color, label=label) for color, label in zip(COLORS, LABELS)]
    fig.legend(handles=handles, loc='lower center', ncol=8 if cols > 1 else 4, frameon=False,
               bbox_to_anchor=(.5, .53/h), fontsize=10, handlelength=1.1, columnspacing=1.4, labelcolor=INK)
    fig.text(.5, .28/h, 'Low inland = share below 200 m among land at least 300 km from water.   '
             'High ground uses all land.   Grey marks excluded ice regions.', color=INK, ha='center', fontsize=9)
    fig.savefig(filename, dpi=160)
    plt.close(fig)


if __name__ == '__main__':
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('sweep', type=Path)
    args = parser.parse_args()
    g = CubeSphere(217)
    geo = Geo(g)
    index = projection(g)
    with np.load(OUTPUTS/'planet-reference'/'earth-n217.npz') as d:
        earth = (d['elevation_m'], Geo(g, ~ice_mask(g)), 'Earth   /   ETOPO')
    rows = []
    for seed in range(1001, 1007):
        row = []
        for rule, label in [('column', 'Control'), ('displaced', 'Displaced water')]:
            path = args.sweep/f'water_load_rule-{rule}'/f'seed{seed}'/'snapshots'/'t+0000.0.npz'
            with np.load(path) as d:
                row.append((d['elevation_m'], geo, f'{label}   /   {seed}'))
        rows.append(row)
    plate([[earth, *rows[1]]], 'Land and sea on the same scale', args.sweep/'reviews'/'earth-1002.png', index)
    plate(rows, 'How the shoreline changes across six worlds', args.sweep/'reviews'/'shore-atlas.png', index)
