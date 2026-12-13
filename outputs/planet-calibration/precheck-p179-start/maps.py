"""Show where the two prescribed runs differ from reconstructed shorelines."""
import json
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
from matplotlib.colors import to_rgba_array
from matplotlib.patches import Patch
import numpy as np
from scripts.earth_history import projection, read_earth, code, COLORS
from starts import OUT


def draw():
    scores = json.loads((OUT/'score.json').read_text())
    runs = {name: np.load(OUT/name/'prescribed.npy') for name in ('control', 'exchange')}
    ink = '#153247'
    contrast = ['#254967', '#b2be95', '#58cdf2', '#ed6a35']
    labels = ['Both wet', 'Both dry', 'Missing land', 'Extra land']
    fig = plt.figure(figsize=(15.2, 10.6), facecolor='#f8f6f0')

    def text(x, y, s, size=11, weight='normal', ha='center'):
        fig.text(x, y, s, ha=ha, va='center', fontsize=size, weight=weight, color=ink)

    text(.032, .953, 'Where does the shoreline match?', 23, 'bold', 'left')
    text(.033, .908, 'Prescribed motion   /   Only the first row informs the start. Each simulation keeps the same volume of water.',
         13, ha='left')
    fig.legend(handles=[Patch(color=c, label=s) for c, s in zip(contrast, labels)], loc='center',
               bbox_to_anchor=(.768, .951), ncol=4, columnspacing=1.3, frameon=False, fontsize=12,
               labelcolor=ink, handlelength=1.2)
    mask, i, j = projection(440)
    for col, name in enumerate(('Reconstructed elevation', 'Original crust mask', 'Experimental crust mask')):
        x = .21+.31*col
        text(x, .86, name, 15, 'bold')
        for row, age in enumerate((250, 245, 240)):
            y = .617-.259*row
            target = read_earth(age)
            earth = target > 0
            if not col:
                text(.039, y+.112, f'{age}\nMa', 13, 'bold')
                palette, values = COLORS, code(target)
                d = scores['control']
                r = (d['start'] if not row else d['prescribed'][str(age)])['1']['Earth']['raw']
                caption = f"{r['land_pct']:.1f}% land   /   Median {r['median_m']:.0f} m"
            else:
                key = ('control','exchange')[col-1]
                model = runs[key][250-age] > 0
                palette = contrast
                values = np.where(earth == model, earth.astype(int), np.where(earth, 2, 3))
                d = scores[key]
                r = (d['start'] if not row else d['prescribed'][str(age)])['1']
                caption = (f"{r['land_errors']['raw']['disagreement_pct']:.2f}% disagreement"
                           f"   /   Median {r['model']['raw']['median_m']:.0f} m")
            ax = fig.add_axes([x-.148, y+.005, .296, .216])
            ax.axis('off')
            img = np.zeros((*mask.shape, 4))
            img[mask] = to_rgba_array(palette)[values[i,j]]
            ax.imshow(img, interpolation='nearest')
            text(x, y-.012, caption, 11.5, 'bold')
    text(.515, .045, 'Disagreement is the fraction of the globe with different wet or dry status on 1° cells. Medians use dry land only.', 11)
    text(.515, .018, 'Scotese & Wright (2018) PALEOMAP  ·  Regridded and coloured under CC BY 4.0   /   Müller et al. (2019)  ·  Rigid rotations and ocean ages', 10)
    fig.savefig(OUT/'comparison.png', dpi=105)
    plt.close(fig)


if __name__ == '__main__':
    draw()
