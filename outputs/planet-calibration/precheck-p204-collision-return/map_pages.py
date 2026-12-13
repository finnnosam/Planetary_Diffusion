"""Static sheets and local interactive comparison for the actual pass 204 map pixels."""
import json

import matplotlib
matplotlib.use('Agg')
from matplotlib import pyplot as plt
from matplotlib.colors import to_hex
import numpy as np
from PIL import Image

from planet_reviews.elevation_shading import CMAP, NORM

INK, SOFT, PAPER, ACCENT = '#132f40', '#516978', '#faf9f4', '#006975'
TITLES = dict(linear='Linear lake storage', exact='Exact lake storage',
              breakup='Funded back-arc sites', reserve='Funded sites and donor reserve')
GUIDED = ['Reconstructed Earth', 'Free motion', 'Prescribed motion']


def label(row):
    return f"{row['land']:.1f}% land    /    {row['median']:,.0f} m land median"


def sheet(size, title, subtitle):
    fig = plt.figure(figsize=size, facecolor=PAPER)
    w, h = size
    fig.text(.55/w, 1.-.57/h, title, size=22, color=INK, weight='bold')
    fig.text(.55/w, 1.-.93/h, subtitle, size=11, color=SOFT)
    return fig


def text(fig, x, y, s, size=11, color=INK, bold=False, center=False):
    w, h = fig.get_size_inches()
    fig.text(x/w, 1.-y/h, s, color=color, size=size, ha='center' if center else 'left',
             weight='bold' if bold else 'normal')


def panel(folder, fig, x, y, width, frame):
    w, h = fig.get_size_inches()
    ax = fig.add_axes([x/w, 1.-(y+.5*width)/h, width/w, .5*width/h])
    with Image.open(folder/frame['src']) as f:
        ax.imshow(f, interpolation='lanczos', interpolation_stage='rgba')
    ax.axis('off')


def finish(fig, path, note, dpi=135):
    w, h = fig.get_size_inches()
    ax = fig.add_axes([.55/w, .92/h, (w-1.1)/w, .12/h])
    cbar = fig.colorbar(matplotlib.cm.ScalarMappable(norm=NORM, cmap=CMAP), cax=ax,
                        orientation='horizontal', ticks=[-6000, -3000, -1000, 0, 1000, 2000, 4000, 6000])
    cbar.outline.set_visible(False)
    cbar.set_ticklabels(['≤ −6 km', '−3', '−1', 'Sea level', '1', '2', '4', '≥ 6 km'])
    cbar.ax.tick_params(colors=SOFT, labelsize=9, length=3)
    text(fig, .55, h-.26, note, 9, SOFT)
    fig.savefig(path, dpi=dpi, facecolor=PAPER)
    plt.close(fig)


def overview(folder, data):
    rule = data['current']
    now = data['worlds'][rule]
    fig = sheet((16., 12.3), 'Six generated planets at the present day',
                'Adopted model   /   '+TITLES[rule]+'   /   250 million years from a supercontinent   /   Raw elevation')
    for i, seed in enumerate(data['seeds']):
        x, y = .55+(i % 3)*5.07, 1.48+(i//3)*3.40
        frame = now[str(seed)]['0']['raw']
        text(fig, x, y, f'World {seed}', 12, ACCENT, True)
        panel(folder, fig, x, y+.12, 4.76, frame)
        text(fig, x+2.38, y+2.75, label(frame), 10, center=True)
    text(fig, .55, 8.28, 'Modern Earth', 12, ACCENT, True)
    panel(folder, fig, .55, 8.4, 4.76, data['modern']['raw'])
    text(fig, 2.93, 11.03, label(data['modern']['raw']), 10, center=True)
    text(fig, 5.63, 8.45, 'Where the six worlds stand', 16, INK, True)
    text(fig, 5.63, 8.85, 'Each world has equal weight. The Earth reference excludes ice regions from the numbers.', 10, SOFT)
    for x, value in zip([5.63, 9.23, 11.23, 13.08], ['Present day', 'Land area', 'Land median', 'Land above 1 km']):
        text(fig, x, 9.41, value, 10, SOFT, True)
    items = [(TITLES[k], [group['0']['raw'] for group in v.values()]) for k, v in data['worlds'].items()]
    items.append(('Modern Earth', [data['modern']['raw']]))
    for n, (name, rows) in enumerate(items):
        y = 9.81+n*.40
        color = ACCENT if name in (TITLES[rule], 'Modern Earth') else INK
        text(fig, 5.63, y, name, 10.8, color, True)
        for x, k, fmt in [(9.23, 'land', '.2f'), (11.23, 'median', ',.0f'), (13.08, 'high', '.2f')]:
            text(fig, x, y, format(np.mean([r[k] for r in rows]), fmt)+(' m' if k == 'median' else '%'), 11, color)
    finish(fig, folder/'six-worlds.png',
           'Equal-area Mollweide projection. Elevations use each world’s solved sea level. Earth uses ETOPO on the same grid.')


def pairs(folder, data):
    current = data['current']
    old = 'exact' if current != 'exact' else 'linear'
    fig = sheet((15, 26.3), 'How the same six starts evolved',
                'Present-day maps   /   Same water inventory   /   Histories diverge after a rule changes')
    for j, key in enumerate([old, current]):
        x = 4.1+6.86*j
        text(fig, x, 1.48, ('Previous   ·   ' if not j else 'Current   ·   ')+TITLES[key],
             14, ACCENT if j else INK, True, True)
        for i, seed in enumerate(data['seeds']):
            y = 1.78+i*3.89
            frame = data['worlds'][key][str(seed)]['0']['raw']
            panel(folder, fig, x-3.28, y, 6.56, frame)
            text(fig, x, y+3.59, f"{seed}    /    "+label(frame), 11, center=True)
    finish(fig, folder/'paired-worlds.png',
           'Raw elevations, equal-area Mollweide projection. Each row shares its starting geography. Compare the distribution of terrain across all six pairs.')


def lowland_sheet(folder, data):
    """The map is the endpoint. The paired chart gives each world its own nine-date mean."""
    from matplotlib.lines import Line2D
    from matplotlib.patches import Rectangle

    current = data['current']
    old = 'exact' if current != 'exact' else 'linear'
    w, h = 16., 13.85
    fig = sheet((w, h), 'Where lowlands connect',
                'The maps show today. Each number is the area of the largest connected lowland in million km². '
                'The chart below compares the last 40 million years.')
    for x, (name, color) in zip([.55, 2.1, 4.57, 7., 9.69], data['legend'], strict=True):
        fig.add_artist(Rectangle((x/w, 1.-1.38/h), .24/w, .16/h, transform=fig.transFigure, facecolor=color,
                                 edgecolor='#acb6af', linewidth=.5))
        text(fig, x+.34, 1.37, name, 10, INK, name == 'Largest lowland')
    text(fig, 11.55, 1.37, 'Raw elevation    /    Above sea and below 200 m', 10, SOFT)
    means = np.zeros((len(data['seeds']), 2))
    previous = '#845047'
    for i, seed in enumerate(data['seeds']):
        x, y = .55+7.65*(i % 2), 1.91+2.49*(i//2)
        for j, key in enumerate([old, current]):
            left = x+3.67*j
            r = data['worlds'][key][str(seed)]['0']['raw']['low']
            who, color = ('Current', ACCENT) if j else ('Previous', previous)
            text(fig, left+1.77, y, f"{seed}   /   {who}     {r['largest']:.2f}", 11, color, True, True)
            panel(folder, fig, left, y+.09, 3.54, r)
            means[i, j] = r['mean']
    fig.add_artist(Line2D([.55/w, 1.-.55/w], [1.-9.08/h]*2, color='#bbc9c7',
                          linewidth=.9, transform=fig.transFigure))
    ref = data['modern']['raw']['low']
    text(fig, .55, 9.57, f"Modern Earth    /    {ref['largest']:.2f}", 14, INK, True)
    panel(folder, fig, .55, 9.89, 4.68, ref)
    text(fig, .55, 12.63, 'ETOPO on the same grid. Ice regions are excluded.', 10, SOFT)
    text(fig, 5.9, 9.57, 'Largest connected lowland   /   Mean of nine dates, million km²', 14, INK, True)
    ax = fig.add_axes([6.47/w, 1.-12.43/h, 5.68/w, 2.41/h], facecolor=PAPER)
    ax.set(xlim=(0, 1.1*max(ref['largest'], means.max())), ylim=(5.55, -.55),
           yticks=np.arange(len(means)), yticklabels=data['seeds'])
    for line in ax.spines.values():
        line.set_visible(False)
    ax.xaxis.grid(True, color='#d7dfda', linewidth=.7)
    ax.tick_params(length=0, pad=8, colors=SOFT, labelsize=10)
    ax.axvline(ref['largest'], color=SOFT, linestyle='--', linewidth=.9)
    for i, row in enumerate(means):
        ax.plot(row, [i, i], color='#829b9c', lw=2, solid_capstyle='round')
        ax.scatter(row, [i, i], s=57, c=[previous, ACCENT], edgecolors=PAPER, zorder=3)
    text(fig, 12.61, 10.16, 'Six-world mean', 12, INK, True)
    for j, (name, color) in enumerate([('Previous', previous), ('Current', ACCENT)]):
        text(fig, 12.61, 10.69+j*.44, f'{name}    {means[:, j].mean():.2f}', 12, color, True)
    text(fig, 12.61, 11.58, f"Earth         {ref['largest']:.2f}", 11, SOFT)
    text(fig, 12.61, 12.25, f'Smaller in {(means[:, 1] < means[:, 0]).sum()} of 6 pairs.', 11, INK, True)
    text(fig, .55, 13.15, f'Previous   /   {TITLES[old]}                 Current   /   {TITLES[current]}', 11, INK, True)
    text(fig, .55, 13.52, 'Connected areas use neighbouring model cells on the sphere. A region can continue across '
         'the map edge. The dashed line marks modern Earth. All maps use an equal-area projection.', 10, SOFT)
    fig.savefig(folder/'lowlands.png', dpi=140, facecolor=PAPER)
    plt.close(fig)


def historical(folder, data):
    fig = sheet((16., 13.42), 'Earth under free and prescribed motion',
                'Both simulations start from the same inferred crust. Prescribed motion applies approximate reconstructed plate rotations.')
    for j, name in enumerate(GUIDED):
        x = 1.31+4.79*j
        text(fig, x+2.25, 1.42, name, 13, ACCENT if j == 2 else INK, True, True)
        for i, age in enumerate([250, 180, 80, 0]):
            frame = data['earth']['frames'][str(age)][j]['raw']
            y = 1.62+i*2.65
            if not j:
                text(fig, .63, y+1.16, f'{age} Ma' if age else 'Today', 10.5, ACCENT, True, True)
            panel(folder, fig, x, y, 4.44, frame)
            text(fig, x+2.22, y+2.42, label(frame), 9.5, center=True)
    finish(fig, folder/'guided-earth.png',
           'One-degree raw elevations. PALEOMAP · Scotese & Wright (2018), CC BY 4.0. Rotations from Müller et al. (2019). Geographic frames may differ.')


def verify(folder, data):
    from itertools import chain
    import collections

    all_worlds = data['worlds']
    assert set(all_worlds) == {'exact', 'linear', data['current']}
    ages = set(map(str, data['ages']))
    for group in all_worlds.values():
        assert set(group) == set(map(str, data['seeds']))
        assert all(set(frames) == ages for frames in group.values())
    frames = data['earth']['frames']
    assert set(frames) == ages and all(len(row) == 3 for row in frames.values())
    assert (folder/data['earth']['link']).is_file()
    worlds = (row for group in all_worlds.values() for dates in group.values() for row in dates.values())
    driven = (row for triplet in frames.values() for row in triplet)
    files = collections.Counter()
    for pair in chain(worlds, driven, [data['modern']]):
        assert set(pair) == {'raw', 'marine'} and pair['marine']['land'] >= pair['raw']['land']-1.e-9
        for row in pair.values():
            for item in ([row, row['low']] if 'low' in row else [row]):
                with Image.open(folder/item['src']) as image:
                    assert image.size == (1920, 960) and image.mode == 'RGBA'
                    image.verify()
                files[item['src']] += 1
    assert max(files.values()) == 1
    assert len(files) == 4*(len(all_worlds)*len(data['seeds'])*len(ages)+1)+6*len(ages)
    print('Checked', len(files), 'map files', flush=True)


def assemble(folder, data):
    from viewer import PAGE
    verify(folder, data)
    overview(folder, data)
    pairs(folder, data)
    lowland_sheet(folder, data)
    historical(folder, data)
    data.update(names=TITLES, labels=GUIDED)
    stops = [-6000., -960., -1.21, 0., 300., 1000., 2000., 3000., 4000., 6000.]
    palette = ', '.join(f'{to_hex(CMAP(NORM(v)))} {50+v/120:.4f}%' for v in stops)
    body = PAGE.replace('@@DATA@@', json.dumps(data, allow_nan=False)).replace('@@PALETTE@@', palette)
    (folder/'index.html').write_text(body, encoding='utf-8')
    print(folder/'index.html')
