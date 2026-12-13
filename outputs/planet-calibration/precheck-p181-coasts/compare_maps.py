"""Printable elevations and six-date comparison with the same inherited mantle in both runs."""
import json
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
from matplotlib.patches import Patch
import numpy as np
from scripts.earth_history import COLORS, code, projection, read_earth
from masks import OUT
from score import files

NAMES = ('Earth','full-slabs','forward-slabs')
AGES = (250,245,240,230,220,210)
INK = '#17344b'
PAPER = '#f8f6ef'
LABELS = ('Reconstructed Earth', 'Full coastline exchange', 'With collision check')
ACCENTS = (INK, '#ad4c22', '#007668')


def data():
    early = json.loads((OUT/'score.json').read_text())
    late = json.loads((OUT/'extension/score.json').read_text())
    result = {}
    for name in NAMES:
        maps = None if name == 'Earth' else np.load(files(name,'prescribed')[1].with_suffix('.npy'))
        arm = name if maps is not None else NAMES[1]
        result[name] = {}
        for age in AGES:
            if age >= 240:
                row = early[arm]['prescribed']['frames'][str(age)]['1']
                z = read_earth(age) if maps is None else maps[250-age]
            else:
                row = late[arm]['frames'][str(age)]['1']
                z = read_earth(age) if maps is None else np.load(OUT/f'extension/{arm}/{age}.npy')
            stats = row['Earth' if maps is None else 'model']['raw']
            result[name][age] = dict(z=z,land=stats['land_pct'],median=stats['median_m'],
                low=stats['bands_pct_land'][0],high=stats['above_1km_pct_land'],
                wrong=row['land_errors']['raw']['disagreement_pct'] if maps is not None else 0.)
    return result


def poster(results):
    mask,i,j = projection(410)
    palette = matplotlib.colors.to_rgba_array(COLORS)
    fig = plt.figure(figsize=(15.5,13.1),facecolor=PAPER)
    def text(x,y,s,size=11,bold=False,align='center',color=INK):
        fig.text(x,y,s,size=size,weight='bold' if bold else 'normal',ha=align,va='center',color=color)
    text(.033,.962,'A collision check for ancient coastlines',23,True,'left')
    text(.034,.922,'Both simulations inherit earlier slabs and follow the same plate motions. The right column keeps oceanic crust where new continents would overlap.',12,False,'left')
    for col,name in enumerate(NAMES):
        x = .213+.308*col
        text(x,.88,LABELS[col],15,True,color=ACCENTS[col])
        for r,age in enumerate((250,240,210)):
            y = .69-.203*r
            if not col:
                text(.037,y+.085,f'{age}\nMa',13,True)
            d = results[name][age]
            image = np.zeros((*mask.shape,4))
            image[mask] = palette[code(d['z'][i,j])]
            ax = fig.add_axes([x-.146,y,.292,.174])
            ax.axis('off')
            ax.imshow(image,interpolation='nearest')
            text(x,y-.012,f"{d['land']:.1f}% land   /   Median {d['median']:.0f} m   /   {d['low']:.1f}% low",11,True)
    bands = ['≤ −4 km','−4 to −2','−2 to −0.2','Shelf','0–200 m','200–500','0.5–1 km','1–2','2–4','>4 km']
    fig.legend(handles=[Patch(color=c,label=k) for c,k in zip(COLORS,bands,strict=True)],loc='center',
               bbox_to_anchor=(.52,.235),ncol=10,columnspacing=1.3,handlelength=1.4,fontsize=11,frameon=False,labelcolor=INK)
    for c,(metric,title) in enumerate([('median','Median land height (m)'),('low','Land at 0–200 m (%)'),
                                        ('wrong','Wet/dry disagreement (% of globe)')]):
        ax = fig.add_axes([.074+.313*c,.083,.265,.099],facecolor=PAPER)
        ax.axvspan(250,240,color='#e9e6dc',zorder=0)
        for n,name in enumerate(NAMES):
            if not n and metric=='wrong':
                continue
            ax.plot(AGES,[results[name][t][metric] for t in AGES],color=ACCENTS[n],lw=2.2,marker='o',ms=4.5)
        ax.set_title(title,fontsize=12,color=INK,weight='bold',loc='left')
        ax.set_xticks(AGES)
        ax.set_xlim(251,209)
        ax.tick_params(colors=INK,labelsize=10,length=0,pad=5)
        ax.spines[:].set_visible(False)
        ax.grid(axis='y',color='#d1d4cc')
        ax.set_axisbelow(True)
    text(.5,.042,'Time in millions of years ago. Shading marks the ten Myr projection from initial velocities. The simulations keep a fixed volume of water.',10.5)
    text(.5,.019,'Scotese & Wright (2018) PALEOMAP  ·  Regridded and coloured under CC BY 4.0   /   Müller et al. (2019, 2022)  ·  Plate histories   /   1° cells',10)
    fig.savefig(OUT/'comparison.png',dpi=110)
    plt.close(fig)


if __name__ == '__main__':
    poster(data())
