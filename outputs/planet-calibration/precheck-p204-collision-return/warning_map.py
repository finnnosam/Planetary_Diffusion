"""Locate the rejected 30 Ma excursion at production resolution, before any map averaging."""
import json

import numpy as np
from matplotlib import pyplot as plt
from planet_grid.fields import nearest_nodes
from maps import CMAP, NORM, OUTPUTS, OUT, CubeSphere, render, view
from map_pages import ACCENT, INK, SOFT, finish, panel, sheet, text


def history(path):
    return [json.loads(s) for s in path.read_text().splitlines()]


def draw():
    g = CubeSphere(217)
    root = OUTPUTS/'earth-motion-198'
    control = history(OUTPUTS/'earth-motion-193'/'complete'/'history.jsonl')
    trial = history(root/'forced'/'history.jsonl')
    free = json.loads((root/'historical'/'seed0'/'history.json').read_text())['series']
    with np.load(root/'forced'/'030.npz') as data:
        z = data['elevation_m'].astype(float)
        assert data['time_myr'] == -30 and z.max() == trial[220]['peak']
    peak = np.argmax(z)
    high = np.flatnonzero(z > 8850.)
    assert len(high) == 2 and set(high)-{peak} <= set(g.nbr[peak])
    colors = [ACCENT, '#516394', '#b34216']
    pixels = view(g)
    name = render(pixels, z, 'site-warning-30', False)
    fig = sheet((14.6, 9.8), 'Two adjacent sites above the height limit',
                '30 Ma   /   Prescribed Earth   /   Rejected trial requiring a funded back-arc site, without the donor reserve')
    text(fig, .56, 1.45, 'Finished elevation on the native grid', 13, INK, True)
    panel(OUT, fig, .55, 1.69, 7.7, {'src': name})
    globe = fig.axes[-1]
    yy, xx = np.where(pixels[0])
    here = np.isin(pixels[1], high)
    center = np.mean(xx[here]), np.mean(yy[here])
    for size, color in [(335, 'white'), (305, colors[2])]:
        globe.scatter(*center, s=size, facecolor='none', edgecolor=color, lw=2.1)

    c = g.xyz[peak]
    east = np.array([-c[1], c[0], 0.])
    east /= np.linalg.norm(east)
    north = np.cross(c, east)
    d = np.linspace(-300., 300., 600)
    x, y = np.meshgrid(d, d[::-1])
    q = c+(x[..., None]*east+y[..., None]*north)*1.e3/g.radius
    q /= np.linalg.norm(q, axis=-1)[..., None]
    sites = nearest_nodes(g, q.reshape(-1, 3)).reshape(x.shape)
    assert set(high) <= set(sites.ravel())
    text(fig, 8.90, 1.45, 'Local view   ·   600 km across', 13, INK, True)
    ax = fig.add_axes([8.90/14.6, 4.26/9.8, 3.85/14.6, 3.85/9.8])
    ax.imshow(CMAP(NORM(z[sites])), interpolation='nearest', extent=(-300, 300, -300, 300))
    for i, node in enumerate(high[np.argsort(z[high])[::-1]]):
        u, v = (a[sites == node].mean() for a in (x, y))
        ax.scatter(u, v, color=colors[2], s=30, edgecolor='white', lw=1.)
        ax.annotate(f'{z[node]:,.0f} m', xy=(u, v), xytext=(1.06, .60-.25*i), xycoords='data',
                    textcoords='axes fraction', color=colors[2], weight='bold', size=11,
                    arrowprops=dict(arrowstyle='-', color=colors[2], lw=1.4, shrinkA=3., shrinkB=4.))
    ax.axis('off')
    text(fig, .55, 5.93, 'The taller site is at 0.19° S, 116.34° E in the model frame.', 10.5, SOFT)
    text(fig, 8.90, 5.93, f'Together the two sites cover {g.area[high].sum()/1.e6:,.0f} km².', 10.5, SOFT)

    ax = fig.add_axes([.073, .163, .864, .153])
    ax.set_facecolor('none')
    ax.spines[:].set_visible(False)
    ax.grid(axis='y', color='#c9d3d4', alpha=.8)
    ax.set_axisbelow(True)
    dates = list(range(40, 19, -1))
    for color, data, label in zip(colors, (control, free, trial),
                                  ('Previous prescribed', 'Trial with free motion', 'Trial with prescribed motion'),
                                  strict=True):
        assert [r['t'] for r in data] == list(range(-250, 1))
        ax.plot(dates, [data[250-t]['peak']/1.e3 for t in dates], color=color, label=label, lw=2., marker='o', ms=3.7)
    ax.axhline(8.85, color=INK, linestyle=(0, (4, 3)), label='8.85 km limit', lw=1.)
    ax.set(ylim=(2.9, 13.4), xlim=(40.1, 19.9), yticks=[4, 8, 12], xticks=dates[::2])
    ax.set_xticklabels([f'{t} Ma' for t in dates[::2]])
    ax.tick_params(colors=SOFT, length=0, pad=6, labelsize=9.5)
    text(fig, .55, 6.53, 'Global maximum after erosion, km', 12, INK, True)
    ax.legend(loc='lower right', bbox_to_anchor=(1.04, 1.05), ncol=4, fontsize=9.5, frameon=False, labelcolor=INK)
    finish(fig, OUT/'warning.png',
           'The full-resolution check precedes all display averaging. The world map and local view share a colour scale that saturates at 6 km.')
    plt.close('all')


if __name__ == '__main__':
    draw()
