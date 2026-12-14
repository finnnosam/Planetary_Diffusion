"""Local map, profile and inundation history for each prescribed lowland."""
import csv

import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
from matplotlib.colors import ListedColormap
from matplotlib.patches import Patch
import numpy as np

from planet_grid.fields import equirect_nodes
from planet_grid.sphere_graph import CubeSphere
from planet_reviews.atlas_terrain import reduce_grid
from scripts.earth_drift import snapshot
from scripts.earth_history import read_earth
from scripts.earth_event_atlas import BOXES, boxes, coords, low, main_water, references
from scripts.earth_event_paths import history
from scripts.earth_event_replay import OUT, ROOT

INK, PAPER = '#15304a', '#f8f8f4'
SEA, LOW, MID, HIGH = '#417aa7', '#89c698', '#e6d3af', '#9f7759'
RED, TEAL = '#b63c26', '#127564'
CASES = {'Australia': ('Australia', -27.5, 'time-40', 'Fixed background'),
         'Amazon': ('Amazon', -3.5, 'time-40', 'Fixed background'),
         'Parana': ('Paraná–Chaco', -30.5, '201-40', 'Background carried by South America'),
         'Europe': ('European Plain', 52.5, None, 'Adjacent terrain')}


def atlas(path, idx):
    with np.load(path) as d:
        return reduce_grid(d['elevation_m'][idx], 4)


def board(region, idx, timeline, branches):
    name, cut, arm, label = CASES[region]
    l, r, b, t = BOXES[region]
    y = np.arange(89.5, -90., -1)
    x = np.arange(-179.5, 180., 1)
    j = (l < x) & (x < r)
    row = np.flatnonzero(y == cut).item()
    history = [d for d in timeline if d['region'] == region and d['group'] == 'low']
    dates = np.array([int(d['age']) for d in history])
    ref = read_earth(0)
    ctrl = atlas(ROOT/'forced/000.npz', idx)
    maps = [ref, ctrl]
    titles = ['Reference  /  0 Ma', 'Prescribed  /  0 Ma']
    if arm:
        maps.append(atlas(OUT/arm/'000.npz', idx))
        titles.append(label+'  /  0 Ma')
    else:
        maps.append(atlas(snapshot(ROOT/'historical', 0, 0), idx))
        titles.append('Free drift  /  0 Ma')
    fig = plt.figure(figsize=(15, 9.4), facecolor=PAPER)
    layout = fig.add_gridspec(3, 3, height_ratios=[1.48, .9, .82], left=.066, right=.97, top=.85,
                             bottom=.105, hspace=.57, wspace=.27)
    fig.text(.065, .931, name, fontsize=24, color=INK, weight='bold')
    fig.text(.066, .893, 'Modern terrain on the 1° atlas grid     /     Dashed line marks the profile below', color=INK, size=11)
    colors = [SEA, LOW, MID, HIGH]
    fig.legend(handles=[Patch(color=c, label=k) for c, k in zip(colors, ['Water', '0–200 m', '200–500 m', '>500 m'])],
               ncol=4, loc='upper right', bbox_to_anchor=(.974, .969), frameon=False, labelcolor=INK)
    cmap = ListedColormap(colors)
    for i, (z, title) in enumerate(zip(maps, titles)):
        ax = fig.add_subplot(layout[0, i])
        ax.imshow(np.searchsorted([0, 200, 500], z), extent=(-180, 180, -90, 90),
                  cmap=cmap, vmin=0, vmax=3, interpolation='nearest', aspect='auto')
        ax.set(xlim=(l, r), ylim=(b, t))
        ax.axhline(cut, color=INK, linewidth=1, linestyle='--')
        ax.set_title(title, loc='left', size=11, weight='bold', color=INK, pad=10)
        ax.set_ylabel('Latitude (°)')
    ax = fig.add_subplot(layout[1, :2])
    for z, c, k in zip(maps, [INK, RED, TEAL], ['Reference', 'Prescribed', label if arm else 'Free drift']):
        ax.plot(x[j], z[row, j], color=c, lw=1.8, label=k)
    ax.set(xlim=(l, r), ylabel='Height (m)', xlabel='Longitude (°)')
    ax.axhspan(0, 200, color=LOW, alpha=.23)
    ax.axhline(0, color=SEA, lw=.8)
    ax.set_title(f'Raw height along {abs(cut)}°{"S" if cut < 0 else "N"}', loc='left', color=INK, weight='bold', size=12)
    ax.margins(y=.24)
    ax.legend(frameon=False, fontsize=9, ncol=3, loc='upper right')
    ax = fig.add_subplot(layout[2, :2])
    for k, c, text in [('raw', '#cea46a', 'Below sea'), ('marine', SEA, 'Marine')]:
        ax.fill_between(dates, 100*np.array([float(d[k]) for d in history]), color=c, label=text)
    ax.set(xlim=(250, 0), ylim=(0, 102), xlabel='Age (Ma)', ylabel='Share (%)')
    ax.set_title('Water on the material under today’s reference lowlands', loc='left', color=INK, weight='bold', size=12)
    ax.legend(frameon=False, ncol=2, loc='upper left', fontsize=9)
    ax = fig.add_subplot(layout[1:, 2])
    if arm:
        for key, c, title in [('forced', RED, 'Prescribed'), (arm, TEAL, 'Held from 40 Ma'), ('pulse-40', INK, 'Time hold through 20 Ma')]:
            rows = [d for d in branches if d['region'] == region and d['arm'] == key and int(d['age']) <= 40]
            ax.plot([int(d['age']) for d in rows], [float(d['marine_wet']) for d in rows], lw=2, color=c, label=title)
        ax.set(xlim=(40, 0), ylim=(0, 1.22*float(history[0]['area'])), xlabel='Age (Ma)', ylabel='Million km²')
        ax.set_title('Marine area on the same lowlands', loc='left', color=INK, weight='bold', size=12)
    else:
        for k, c in [('z', RED), ('mantle', TEAL), ('sea', INK)]:
            ax.plot(dates, [float(d[k]) for d in history], lw=2, color=c,
                    label={'z': 'Above sea', 'mantle': 'Mantle support', 'sea': 'Solved sea'}[k])
        ax.set(xlim=(250, 0), xlabel='Age (Ma)', ylabel='Metres')
        ax.set_title('Mean height and support', loc='left', color=INK, weight='bold', size=12)
    ax.legend(frameon=False, fontsize=9, loc='upper left')
    for ax in fig.axes:
        ax.tick_params(labelsize=9, colors=INK)
        ax.set_facecolor(PAPER)
        ax.spines[['top', 'right']].set_visible(False)
        ax.spines[['left', 'bottom']].set_color('#a3acb3')
    fig.text(.066, .026, 'Scotese & Wright (2018) PALEOMAP, CC BY 4.0, regridded   /   Müller et al. (2019) rigid approximation   /   '
             'Histories track native cells with 0–200 m reference land at 0 Ma', size=9, color=INK)
    fig.savefig(OUT/f'{region}.png', dpi=120)
    plt.close(fig)


def openings(g, idx):
    """Use modern addresses for the grid test, actual historical coordinates for the sill."""
    with np.load(OUT/'paths.npz') as p:
        j, w, live = p['modern'], p['world'], p['live']
    ref = references(g)
    loc = boxes(*coords(g.xyz[j]))['Australia']
    fig, axes = plt.subplots(2, 3, figsize=(15.5, 8.6), facecolor=PAPER)
    fig.subplots_adjust(left=.06, right=.97, bottom=.114, top=.81, hspace=.54, wspace=.2)
    fig.text(.06, .93, 'Two routes to inundation', color=INK, size=22, weight='bold')
    fig.text(.06, .866, 'Australia     /     The same material locations plotted in modern coordinates', color=INK, size=12)
    fig.text(.06, .448, 'Amazon     /     The route to the main ocean in historical coordinates', color=INK, size=12)
    colors = [PAPER, SEA, '#9870ac', LOW, MID]
    names = ['Outside sample', 'Open sea', 'Enclosed', '0–200 m', '>200 m']
    fig.legend(handles=[Patch(color=c, label=k) for c, k in zip(colors, names)], ncol=3,
               loc='upper right', bbox_to_anchor=(.977, .981), frameon=False, labelcolor=INK)
    for i, (title, t, arm) in enumerate([('Departure', 200, None), ('Prescribed', 199, None),
                                        ('Parent frame and remnant', 199, 'retain-200')]):
        with np.load(history(t) if arm is None else OUT/arm/f'{t:03}.npz') as d:
            z = d['elevation_m']
        h = np.select([main_water(z, g), z <= 0, low(z)], [1, 2, 3], 4)
        display = np.zeros(g.size)
        q = loc & live[t]
        display[j[q]] = h[w[t, q]]
        ax = axes[0, i]
        ax.imshow(display[idx], extent=(-180, 180, -90, 90), vmin=0, vmax=4, cmap=ListedColormap(colors),
                  interpolation='nearest', aspect='auto')
        ax.contour(np.arange(360)-179.5, 89.5-np.arange(180), low(read_earth(0)), [.5], colors=INK, linewidths=.5)
        ax.set(xlim=(112, 154), ylim=(-39, -11))
        ax.set_title(f'{t} Ma   /   {title}', loc='left', color=INK, size=11, weight='bold')
    for ax, (t, key, label, k) in zip(axes[1], [(40, 'elevation_m', 'Committed', 169747),
                                                (39, 'before', 'Before erosion', 169529),
                                                (39, 'elevation_m', 'Committed', 169747)]):
        with np.load(history(t)) as d:
            z = d[key]
        h = np.select([main_water(z, g), z <= 0, low(z)], [1, 2, 3], 4)
        ax.imshow(h[idx], extent=(-180, 180, -90, 90), vmin=0, vmax=4, cmap=ListedColormap(colors),
                  interpolation='nearest', aspect='auto')
        ax.scatter(*coords(g.xyz[[k]]), s=100, facecolor='none', edgecolor='#ffdf43', lw=2.5)
        ax.set(xlim=(-75, -52), ylim=(-13, 5), xlabel='Longitude (°)')
        ax.set_title(f'{t} Ma   /   {label}   /   sill {z[k]:+.1f} m', loc='left', color=INK, size=11, weight='bold')
    for ax in axes[:, 0]:
        ax.set_ylabel('Latitude (°)')
    for ax in axes.ravel():
        ax.tick_params(labelsize=9, colors=INK)
    fig.text(.06, .032, 'Black outlines mark modern reference lowlands. Yellow rings mark the limiting sill.   /   '
             'Scotese & Wright (2018), CC BY 4.0, regridded   /   Müller et al. (2019)', size=9, color=INK)
    fig.savefig(OUT/'Openings.png', dpi=120)
    plt.close(fig)


def mountains(idx):
    from scripts.earth_event_ranges import LONGITUDES
    data = [read_earth(0), atlas(ROOT/'forced/000.npz', idx), atlas(OUT/'network-85/000.npz', idx)]
    labels = ['Reference', 'Prescribed', 'Keep hosts inside network']
    fig, axes = plt.subplots(2, 3, figsize=(15, 7.6), facecolor=PAPER, height_ratios=[1.15, 1])
    fig.subplots_adjust(left=.06, right=.97, bottom=.14, top=.82, hspace=.46, wspace=.21)
    fig.text(.06, .918, 'Where the high terrain forms', color=INK, fontsize=23, weight='bold')
    fig.text(.06, .87, 'India to Tibet at 0 Ma     /     Raw 1° heights, relative to each solved sea', color=INK, size=11)
    colors = [SEA, LOW, MID, HIGH, '#924837', '#642537']
    fig.legend(handles=[Patch(color=c, label=k) for c, k in zip(colors, ['Water', '0–200', '200–1k', '1–3k', '3–4k', '>4k m'])],
               ncol=3, loc='upper right', bbox_to_anchor=(.97, .964), frameon=False, labelcolor=INK)
    for z, title, ax in zip(data, labels, axes[0]):
        ax.imshow(np.searchsorted([0, 200, 1000, 3000, 4000], z), extent=(-180, 180, -90, 90),
                  cmap=ListedColormap(colors), vmin=0, vmax=5, interpolation='nearest', aspect='auto')
        for lon in LONGITUDES:
            ax.axvline(lon, color=INK, lw=1, ls='--')
        ax.set(xlim=(68, 101), ylim=(20, 41))
        ax.set_title(title, loc='left', color=INK, weight='bold', size=12)
    lat = 89.5-np.arange(180)
    x = np.arange(360)-179.5
    for ax, lon in zip(axes[1], LONGITUDES):
        for z, c, title in zip(data, [INK, RED, TEAL], labels):
            ax.plot(lat, z[:, abs(x-lon) < 2].mean(1), color=c, label=title, lw=2)
        ax.set_title(f'{lon}° E   /   mean across 4°', loc='left', color=INK, weight='bold', size=12)
        ax.set(xlim=(20, 40), ylim=(-4400, 5800), xlabel='Latitude (° N)')
        ax.axhline(0, color=SEA, lw=.7)
        ax.set_facecolor(PAPER)
        ax.spines[['top', 'right']].set_visible(False)
    axes[1, 0].set_ylabel('Height (m)')
    axes[1, 0].legend(frameon=False, fontsize=8, loc='upper left')
    fig.text(.06, .035, 'Scotese & Wright (2018) PALEOMAP, CC BY 4.0, regridded    /    Müller et al. (2019) rigid approximation    /    Network test from 85 Ma', color=INK, size=9)
    fig.savefig(OUT/'Himalayas.png', dpi=120)
    plt.close(fig)


if __name__ == '__main__':
    graph = CubeSphere(217)
    index = equirect_nodes(graph, 720)
    with (OUT/'timeline.csv').open() as f:
        series = list(csv.DictReader(f))
    with (OUT/'branches.csv').open() as f:
        tests = list(csv.DictReader(f))
    for region in CASES:
        board(region, index, series, tests)
    mountains(index)
    openings(graph, index)
