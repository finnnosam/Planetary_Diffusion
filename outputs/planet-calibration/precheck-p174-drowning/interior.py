"""Common continental interior and errors relative to measured modern relief."""
import json

import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
from matplotlib.patches import Patch
import numpy as np
from planet_grid.fields import nearest_nodes

from modern import earth, CubeSphere, distance_to, ice_mask, OUT, ROOT, LONG, PAIR


def plot():
    g = CubeSphere(217)
    z, c, box = earth(g)
    heights, continents = [z], [c]
    for path in [ROOT/'forced', *(LONG/k for k in PAIR)]:
        with np.load(path/'000.npz') as d:
            heights.append(d['elevation_m'])
            continents.append(d['continental'].astype(bool))
    valid = ~ice_mask(g)
    shared = valid.copy()
    for cont in continents:
        shared &= cont & (distance_to(~cont, g.nbr, g.dist, 301e3) >= 300e3)
    a = g.area
    def pct(m, region=shared):
        return float(100*a[m & region].sum()/a[region].sum())
    keys = ['earth','original', *PAIR]
    result = dict(area_pct=pct(shared, valid), box_pct=pct(shared, box))
    # One equal-area projection, sampled directly at native cells.
    h = 400
    x, y = np.meshgrid((np.arange(2*h)+.5)/h-1, 1-(np.arange(h)+.5)*2/h)
    mask = x*x+y*y <= 1
    theta = np.arcsin(y[mask])
    lon = np.pi*x[mask]/np.cos(theta)
    lat = np.arcsin((2*theta+np.sin(2*theta))/np.pi)
    p = np.column_stack((np.cos(lat)*np.cos(lon), np.cos(lat)*np.sin(lon), np.sin(lat)))
    idx = nearest_nodes(g, p)
    paper, ink = '#f7f5ee', '#17344b'
    labels = ['Outside comparison', 'Above sea level', '0 to 500 m below', 'Over 500 m below']
    colors = ['#dfe3de','#509371','#f2b448','#a62d55']
    palette = matplotlib.colors.to_rgba_array(colors)
    names = ['Earth today  /  ETOPO', 'Original prescribed motion', 'Inherited slabs + background', 'Inherited slabs only']
    fig = plt.figure(figsize=(14, 10), facecolor=paper)
    def text(x,y,s,size=12,bold=False):
        fig.text(x,y,s,fontsize=size,color=ink,weight='bold' if bold else 'normal')
    text(.04,.94,'Where does the model put continental interiors underwater?',23,True)
    text(.04,.899,'All four maps highlight the same locations, at least 300 km from oceanic crust in every case. '
         'Grey areas are excluded.')
    for n,(key,name,v) in enumerate(zip(keys,names,heights, strict=True)):
        w = result[key] = dict(wet=pct(v<=0), deep=pct(v < -500), false_wet=pct((v<=0)&(z>0)),
                               false_dry=pct((v>0)&(z<=0)), box_wet=pct(v<=0,box))
        x, y = .04+.475*(n%2), .524-.382*(n//2)
        text(x,y+.319,name,15,True)
        arr = np.zeros((*mask.shape,4))
        arr[mask] = palette[np.where(shared, 1+(v<=0).astype(int)+(v < -500), 0)[idx]]
        ax = fig.add_axes([x,y,.437,.306])
        ax.imshow(arr, interpolation='nearest')
        ax.axis('off')
        text(x+.033,y-.018,f"{w['wet']:.1f}% underwater     /     {w['deep']:.1f}% deeper than 500 m",13)
    fig.legend(handles=[Patch(color=c,label=k) for c,k in zip(colors,labels)],loc='center',
               bbox_to_anchor=(.5,.079), ncol=4, frameon=False, fontsize=13, labelcolor=ink)
    text(.04,.028,'Area weighted on the native grid, excluding ice regions. Earth crust proxy from Müller et al. (2019) ocean ages. '
         'All simulations use the original crust transfer.',10)
    fig.savefig(LONG/'interior.png', dpi=110)
    plt.close(fig)
    print(result)
    (OUT/'interior.json').write_text(json.dumps(result, indent=2, allow_nan=False))


if __name__ == '__main__':
    plot()
