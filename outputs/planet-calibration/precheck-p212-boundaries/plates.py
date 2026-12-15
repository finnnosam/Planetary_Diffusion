"""Contact sheets and native edge geometry for visual inspection."""
from contextlib import nullcontext

import numpy as np
from PIL import Image, ImageDraw, ImageFont

from planet_grid.sphere_graph import CubeSphere
from measure import Edges
from reference import OUT, MODES, AGES

COLORS = ('#1c5076', '#d13c26', '#008671', '#9d57ad')


def panel(e, age, mode, w, x=0., y=0., span=360., layer='both', data=None):
    scale = w/span
    im = Image.new('RGB', (w, w//2), '#f9f8f3')
    draw = ImageDraw.Draw(im)
    for k in range(-360, 361, 10 if span < 120 else 30):
        px, py = w/2+(k-x)*scale, w/4+(y-k)*scale
        draw.line((px, 0, px, w), '#d7dddd')
        draw.line((0, py, w, py), '#d7dddd')
    with (np.load(OUT/f'edges/{age:03}.npz') if data is None else nullcontext(data)) as a:
        ref, model = a['ref'], a[mode]
        direct, far = a['direct'], a[mode+'_sim'] > 100
        for i, ids in enumerate((model[~far], model[far], ref[direct], ref[~direct])):
            if (layer == 'model' and i >= 2) or (layer == 'reference' and i < 2):
                continue
            u, v, r, s = e.lines[ids].T
            u = (u-x+180)%360-180
            r = u+(r-x-u+180)%360-180
            points = np.stack((u, y-v, r, y-s), axis=1)*scale+[w/2,w/4,w/2,w/4]
            width = (3 if i < 2 else 2) if span < 120 or w >= 1500 else 1
            for line in points[(np.abs(u) < span*.51) & (np.abs(v-y) < span*.26)]:
                draw.line(tuple(line), COLORS[i], width)
    return im


def sheet(e, mode, ages, w, name, center=(0., 0., 360.), layers=('both',)):
    h = w//2
    rows = [(t, k) for t in ages for k in layers]
    out = Image.new('RGB', (2*w+12, ((len(rows)+1)//2)*(h+32)), 'white')
    draw = ImageDraw.Draw(out)
    font = ImageFont.load_default(size=17)
    for n, (age, layer) in enumerate(rows):
        x, y = (n%2)*(w+12), n//2*(h+32)
        draw.text((x+3, y+4), f'{age} Ma    {mode}    {layer}', '#1d3349', font=font)
        out.paste(panel(e, age, mode, w, *center, layer), (x, y+29))
    out.save(OUT/name)


if __name__ == '__main__':
    e = Edges(CubeSphere(217))
    for k in range(0, len(AGES), 10):
        sheet(e, 'measured', AGES[k:k+10], 560, f'sheet-{k//10}.png')
    for m in MODES:
        sheet(e, m, [200, 190, 0], 780, m+'.png', layers=('reference','model'))
    sheet(e, 'physical', [0], 890, 'pacific.png', (185, 17, 83), ('reference','model'))
    sheet(e, 'physical', [200, 190], 890, 'south.png', (65, -45, 118), ('reference','model'))
