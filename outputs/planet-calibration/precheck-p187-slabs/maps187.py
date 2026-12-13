"""Compare mapped and predicted coverage, plotted at the modern column positions."""
import matplotlib as mpl
mpl.use('Agg')
import matplotlib.pyplot as plt
from matplotlib.patches import Patch
import numpy as np

from planet_grid.fields import equirect_nodes
from paths import OUT, regions
from trench import predict


def main():
    g, c, ix, _, _ = regions()
    with np.load(OUT/'reference.npz') as f, np.load(OUT/'past.npz') as m:
        target = np.logical_or.reduce([f[k[6:]] for k in f.files if k.startswith('valid_')])
        pred, _ = predict(*(m[k] for k in ['distance', 'side', 'normal', 'retreat', 'incoming']))
    paper, ink, muted = '#fcfbf7', '#132d40', '#456175'
    palette = ['#e5eff3', '#dedfd9', '#6052a1', '#e87742', '#007365']
    fig = plt.figure(figsize=(14, 8.5), facecolor=paper)
    fig.text(.04, .935, 'Where did the slab reach inland?', size=23, weight='bold', color=ink)
    fig.text(.04, .892, 'Coverage from 12 Myr of trench motion compared with reconstructed flat slabs',
             size=14, color=muted)
    fig.legend(handles=[Patch(color=palette[i], label=s) for i, s in
                        [(4, 'Both'), (2, 'Mapped only'), (3, 'Predicted only'), (1, 'Other continental crust')]],
               loc='center left', bbox_to_anchor=(.032, .841), frameon=False, ncol=4, fontsize=12, labelcolor=ink)
    nodes = equirect_nodes(g, 1080)
    for j, t in enumerate([90, 49, 27, 12, 0]):
        west = j < 2
        extent = [-126, -100, 30, 49] if west else [-85, -50, -56, 14]
        box = [.04, .444-.346*j, .260, .284] if west else [.326+.219*(j-2), .098, .201, .63]
        ax = fig.add_axes(box)
        code = c.astype(int)
        code[ix] += target[t] + 2*pred[t]
        ax.imshow(code[nodes], extent=(-180, 180, -90, 90), interpolation='nearest',
                  cmap=mpl.colors.ListedColormap(palette), vmin=0, vmax=4)
        ax.set(xlim=extent[:2], ylim=extent[2:], aspect=1/np.cos(np.radians(np.mean(extent[2:]))))
        ax.set_axis_off()
        name = 'Western US' if west else 'Andes'
        time = f'{t} Ma' if t else 'today'
        ax.set_title(f'{name}  /  {time}', color=ink, weight='bold', size=13, pad=8)
    fig.text(.04, .049, 'Each column is shown at its present position, including shelves. Orange marks predictions outside the mapped outlines.',
             color=ink, size=11)
    fig.text(.04, .021, 'Source   Müller et al. (2019) v2   /   Maps share some trench sections. Missing outlines do not establish slab withdrawal.',
             color=muted, size=10)
    fig.savefig(OUT/'coverage.png', dpi=110)


if __name__ == '__main__':
    main()
