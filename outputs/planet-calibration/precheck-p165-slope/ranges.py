"""Show the largest high regions at 0 Myr at common scale. Run from repo root with the sweep folder."""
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
from planet_tectonics.graphops import components


INK = '#193749'
PAPER = '#faf8f0'
PALETTE = ['#31698b', '#97caa0', '#699873', '#e0d5a0', '#d69250', '#bb5734', '#802248', '#441241']
BANDS = [0, 200, 500, 1000, 2000, 3000, 4000]
LABELS = ['Water', '0–200 m', '200–500 m', '0.5–1 km', '1–2 km', '2–3 km', '3–4 km', '≥ 4 km']


def region(g, z, valid):
    high = valid & (z >= 4000.)
    if high.any():
        labels = components(high, g.nbr)
        areas = np.bincount(labels[high], weights=g.area[high])
        group = high & (labels == areas.argmax())
        centre = np.average(g.xyz[group], axis=0, weights=g.area[group])
        centre /= np.linalg.norm(centre)
        area = areas.max()/1e9
    else:
        centre = g.xyz[np.where(valid, z, -np.inf).argmax()]
        area = 0.
    return centre, area


def project(g, centre):
    """Azimuthal equidistant projection centred on the largest 4 km patch or the highest cell."""
    east = np.cross([0., 0., 1.], centre)
    east = east/np.linalg.norm(east) if np.linalg.norm(east) > 1e-10 else np.array([1., 0., 0.])
    north = np.cross(centre, east)
    x, y = np.meshgrid(np.arange(-2495, 2500, 10), np.arange(1495, -1500, -10))
    radius = np.hypot(x, y)
    theta = radius*1000./g.radius
    rays = (x[..., None]*east+y[..., None]*north)/radius[..., None]
    point = np.cos(theta)[..., None]*centre+np.sin(theta)[..., None]*rays
    return nearest_nodes(g, point.reshape(-1, 3)).reshape(x.shape)


def panel(fig, g, z, valid, left, top, title):
    centre, area = region(g, z, valid)
    idx = project(g, centre)
    rgb = matplotlib.colors.to_rgba_array(PALETTE+['#cccac3'])
    band = np.searchsorted(BANDS, z, side='right')
    band[z == 0.] = 0
    img = rgb[np.where(valid[idx], band[idx], len(PALETTE))]
    ax = fig.add_axes([left, top-.119, .30, .119])
    ax.imshow(img, interpolation='nearest', aspect='auto')
    ax.axis('off')
    ax.set_title(title, loc='left', fontsize=11, weight='bold', color=INK, pad=6)
    label = f'{area:,.0f} thousand km²' if area else 'No cells ≥ 4 km'
    ax.set_title(label, loc='right', fontsize=10, color=INK, pad=6)


if __name__ == '__main__':
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('sweep', type=Path)
    sweep = parser.parse_args().sweep
    g = CubeSphere(217)
    seeds = sorted((sweep/'flow_slope-column').glob('seed[0-9]*'))
    if len(seeds) != 6:
        raise ValueError('Expected six completed seeds')
    fig = plt.figure(figsize=(12, 18.15), facecolor=PAPER)
    with np.load(OUTPUTS/'planet-reference'/'earth-n217.npz') as d:
        panel(fig, g, d['elevation_m'], ~ice_mask(g), .667, .96, 'Earth')
    fig.text(.035, .95, 'How much high ground stays together?', size=18, weight='bold', color=INK)
    fig.text(.035, .915, 'Each map spans 5,000 × 3,000 km at the centre. Dark purple marks land at or\n'
             'above 4 km. The number gives the area of the largest connected patch.', size=11, color=INK, linespacing=1.5)
    fig.text(.035, .875, 'Present day  /  46 km grid  /  North up  /  Heights above sea level', size=10, color=INK)
    fig.legend(handles=[Patch(color=c, label=l) for c, l in zip(PALETTE, LABELS)], loc='lower left',
               bbox_to_anchor=(.027, .83), frameon=False, ncol=4, handlelength=1., labelcolor=INK, fontsize=10)
    for i, seed in enumerate(seeds):
        for row, (rule, name) in enumerate([('uniform', 'Control'), ('column', 'Column')]):
            path = sweep/f'flow_slope-{rule}'/seed.name/'snapshots'/'t+0000.0.npz'
            with np.load(path) as d:
                panel(fig, g, d['elevation_m'], np.ones(g.size, bool), .033+.317*(i % 3),
                      .795-.405*(i//3)-.182*row, f'{seed.name[4:]}   /   {name}')
    fig.text(.035, .043, 'Views are centred separately on the largest patch, or the highest cell when no patch exists.',
             size=10, color=INK)
    fig.text(.035, .023, 'The outlines follow the model grid. Earth uses ETOPO sampled on that grid, with ice regions excluded.',
             size=10, color=INK)
    fig.savefig(sweep/'reviews'/'high-ground.png', dpi=140)
    plt.close(fig)
