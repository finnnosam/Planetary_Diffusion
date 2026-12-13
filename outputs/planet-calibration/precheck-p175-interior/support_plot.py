"""Compare the two common-start windows and the frozen replay."""
import json
from pathlib import Path
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
from matplotlib.patches import Patch
from matplotlib.lines import Line2D
import numpy as np

from analysis_windows import AGES, OUT, CASES
from scripts.earth_history import COLORS, projection, code, read_earth
from planet_reviews.atlas_terrain import readings

DEST = Path('outputs/earth-support-175')
PAPER, INK, FIXED, ACTUAL, DRAW = '#faf8f1','#16324c','#087770','#b64522','#ca997d'


def text(fig,x,y,label,sz=12,bold=False,center=False,c=INK):
    fig.text(x,y,label,fontsize=sz,color=c,weight='bold' if bold else 'normal',
             ha='center' if center else 'left')


def window(fig,w,n):
    r = json.loads((OUT/f'result{w}.json').read_text())
    ages = [w]+AGES[w]
    arms = r['arms']
    x = .067+.49*n
    axes = []
    text(fig,x,.841,('Early   /   250 to 210 Ma' if w==250 else 'Late   /   50 Ma to today'),16,True)
    for i,(key,label) in enumerate([('wet','Continental interior below sea level (%)'),
                                    ('median_m','Median elevation of dry land (m)')]):
        ax = fig.add_axes([x,.66-.205*i,.405,.125],facecolor=PAPER)
        axes.append(ax)
        ax.set_title(label,loc='left',fontsize=12,color=INK,pad=9,weight='bold')
        vals = {}
        for k in CASES:
            log = (OUT/f'w{w}-{k}/log.jsonl').read_text().splitlines()
            if key=='wet':
                vals[k] = [json.loads(log[0])['far']['wet']]+[arms[k]['data'][str(t)]['far']['wet'] for t in ages[1:]]
            else:
                with np.load(OUT/f'w{w}-{k}/{w}.npz') as st:
                    start = readings(st['grid'])['raw'][key]
                vals[k] = [start]+[arms[k]['data'][str(t)]['raw'][key] for t in ages[1:]]
        if i==1:
            ref = [readings(read_earth(w))['raw'][key]]+[r['earth'][str(t)]['raw'][key] for t in ages[1:]]
            ax.plot(ages,ref,'o-',color=INK,lw=2,ms=4)
        for k in CASES[2:]:
            ax.plot(ages,vals[k],color=DRAW,alpha=.85,lw=1.5)
        for k,c in [('actual',ACTUAL),('held',FIXED)]:
            ax.plot(ages,vals[k],marker='o',color=c,lw=2.5,ms=4)
        ax.set_xlim(w+1,ages[-1]-1)
        ax.set_xticks(ages,[f'{t} Ma' if t else 'Today' for t in ages])
        ax.grid(axis='y',color='#dbdfdb')
        ax.spines[:].set_visible(False)
        ax.tick_params(colors=INK,length=0,pad=5,labelsize=11)
    return axes


def maps(fig,age,w,y):
    mask,i,j = projection(300)
    palette = matplotlib.colors.to_rgba_array(COLORS)
    for n,k in enumerate(['earth','actual','held']):
        if k=='earth':
            z = read_earth(age)
        else:
            with np.load(OUT/f'w{w}-{k}/{age}.npz') as d:
                z = d['grid']
        image = np.zeros((*mask.shape,4))
        image[mask] = palette[code(z[i,j])]
        x = .087+n*.301
        ax = fig.add_axes([x,y,.28,.137])
        ax.imshow(image,interpolation='nearest')
        ax.axis('off')
        if y>.2:
            text(fig,x+.14,y+.144,['Reconstructed Earth','Changing background','Stationary background'][n],
                 13,True,True,[INK,ACTUAL,FIXED][n])
    text(fig,.046,y+.064,f'{age} Ma' if age else 'Today',12,True,True)


def plot():
    DEST.mkdir(exist_ok=True)
    fig = plt.figure(figsize=(15.6,14),facecolor=PAPER)
    text(fig,.04,.948,'How much does the changing mantle flood the continents?',23,True)
    text(fig,.04,.915,'Each group starts with identical crust and mantle. Plate motions follow the reconstruction. '
         'Slabs and hotspots keep evolving in every run.',13)
    legend = [Line2D([0],[0],lw=3,color=c,label=k) for k,c in
              [('Ordinary background',ACTUAL),('Four alternative histories',DRAW),
               ('Stationary background',FIXED),('PALEOMAP',INK)]]
    fig.legend(handles=legend,loc='center',bbox_to_anchor=(.5,.882),ncol=4,frameon=False,fontsize=12,labelcolor=INK)
    a = window(fig,250,0)
    b = window(fig,50,1)
    for left,right in zip(a,b):
        lo,hi = zip(left.get_ylim(),right.get_ylim())
        for ax in (left,right):
            ax.set_ylim(min(lo),max(hi))
    maps(fig,210,250,.254)
    maps(fig,0,50,.109)
    bands = ['≤ −4 km','−4 to −2','−2 to −0.2','Shelf','0–200 m','200–500','0.5–1 km','1–2','2–4','>4 km']
    fig.legend(handles=[Patch(color=c,label=k) for c,k in zip(COLORS,bands)],loc='center',
               bbox_to_anchor=(.5,.078),ncol=10,frameon=False,labelcolor=INK,fontsize=11,columnspacing=1.1)
    text(fig,.5,.042,'Early starts include inherited slabs. Late starts branch from the original prescribed history after '
         'the rift repair. Compare within each window.',11,center=True)
    text(fig,.5,.02,'Interior begins 300 km from oceanic crust. Heights use 1° cells. PALEOMAP · Scotese & Wright (2018) '
         '· CC BY 4.0 · Müller et al. (2019, 2022)',10,center=True)
    fig.savefig(DEST/'windows.png',dpi=100)
    plt.close(fig)


if __name__=='__main__':
    plot()
