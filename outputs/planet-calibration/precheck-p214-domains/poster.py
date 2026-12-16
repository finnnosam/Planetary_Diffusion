"""Plot the same encoded map layers as the offline comparison."""
from base64 import b64decode
from io import BytesIO
import json
from pathlib import Path
import sys

import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
from matplotlib.colors import ListedColormap
import numpy as np
from PIL import Image
from planet_grid.paths import OUTPUTS


def run(page):
    out = OUTPUTS/'earth-motion-214'
    text = (out/page).read_text(encoding='utf8')
    data, _ = json.JSONDecoder().raw_decode(text.split('const data=')[1])
    frames = {r['age']:r for r in data['frames']}
    cmap = ListedColormap(data['colors'])
    today = 0 if 0 in frames else 150
    fig, axes = plt.subplots(4,3, figsize=(15,11.7),facecolor='#f5f5ef')
    fig.subplots_adjust(left=.025, right=.975, top=.913, bottom=.067, hspace=.24, wspace=.045)
    ink = '#17364a'
    fig.text(.025,.96,'Prescribed Earth   /   source coordinates and simulated boundaries',
             fontsize=20, color=ink, weight='bold')
    f = frames[150]
    for ax, key, title in zip(axes[0], ('raw', 'aligned', 'measured'),
                            ('Original atlas', 'Atlas in Müller frame', 'Previous simulation'), strict=True):
        z = f[key] if key != 'measured' else f[key]['previous']['terrain']
        ax.imshow(np.frombuffer(b64decode(z), dtype=np.uint8).reshape(180,360), cmap=cmap, vmin=0, vmax=9)
        ax.set_title('150 Ma  ·  '+title, color=ink)
    for row, t in zip(axes[1:], (190,150,today), strict=True):
        f = frames[t]
        for ax, key, title in zip(row, ('ref','previous','trial'),
                                 ('Reconstructed boundaries','Previous simulation','New simulation'), strict=True):
            z = f[key] if key == 'ref' else f['measured'][key]['lines']
            ax.imshow(Image.open(BytesIO(b64decode(z))).convert('RGB'))
            ax.set_title((f'{t} Ma' if t else 'Today')+'  ·  '+title, color=ink)
    for ax in axes.ravel():
        ax.axis('off')
    fig.text(.025,.036,'Original slab scaling. Green within 100 km of the reference, amber within 250 km, red beyond 250 km. Fixed latitude and longitude.', color=ink, fontsize=11)
    fig.text(.025,.014,'Scotese & Wright (2018) PALEOMAP, regridded and coloured under CC BY 4.0. Rotations from PaleoAtlas v3 and Müller et al. (2019).', color=ink, fontsize=10)
    fig.savefig(out/Path(page).with_suffix('.png'),dpi=95)
    plt.close(fig)


if __name__ == '__main__':
    run(sys.argv[1] if len(sys.argv)>1 else 'index.html')
