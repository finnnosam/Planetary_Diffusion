"""Illustrate the footprint test using the stored counts of independent continental claims."""
import json
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
from matplotlib.patches import Patch
import numpy as np
from planet_grid.sphere_graph import CubeSphere
from planet_grid.fields import equirect_nodes
from scripts.earth_history import projection
from track import OUT


def main():
    d = json.loads((OUT/'overlap.json').read_text())
    fig = plt.figure(figsize=(14, 9.3), facecolor='#f8f6ef')
    ink = '#18344b'
    colors = ['#cddfe8','#98aa82','#b24b12','#ffad33']
    palette = matplotlib.colors.to_rgba_array(colors)

    def text(x, y, s, size=11, bold=False, ha='center'):
        fig.text(x, y, s, ha=ha, va='center', color=ink, size=size, weight='bold' if bold else 'normal')

    text(.036, .945, 'When two plates claim the same ground', 23, True, 'left')
    text(.037, .894, 'Continental crust at 240 Ma if the starting plates move as rigid pieces. Each follows the same prescribed rotations in both tests.',
         12.5, ha='left')
    mask, i, j = projection(550, rows=720)
    idx = equirect_nodes(CubeSphere(217),720)[i,j]
    counts = np.load(OUT/'claims10.npz')['counts']
    for col, title in enumerate(['Original crust mask','Experimental crust mask']):
        x = .268+.464*col
        text(x,.827,title,16,True)
        ax = fig.add_axes([x-.219,.476,.438,.334])
        ax.axis('off')
        n = counts[col]
        codes = np.select([n==0,n==1,n>np.maximum(counts[2],1)], [0,1,3], default=2)
        image = np.zeros((*mask.shape,4))
        image[mask] = palette[codes[idx]]
        ax.imshow(image, interpolation='nearest')
        text(x,.454,f"{d['10']['duplicate'][col]/1e6:.2f} million km² counted more than once",12,True)
    fig.legend(handles=[Patch(color=c, label=s) for c,s in zip(colors,
               ['Oceanic crust','One continental claim','Overlap on shared crust','Overlap involving exchanged sites'])],
               loc='center',bbox_to_anchor=(.5,.395),ncol=4,frameon=False,labelcolor=ink,fontsize=11)
    text(.038,.335,'Extra continental area lost in the experimental run',15,True,'left')
    text(.96,.335,'Million km²   /   Relative to the original',11,False,'right')
    for r, step in enumerate(('5','10')):
        y = .26-r*.102
        text(.042,y,f'{250-int(step)} Ma',12,True,'left')
        for k, (key, name, color) in enumerate([('observed_gap','In the simulation','#206181'),
                                               ('overlap_gap','From rigid overlap','#b24b12')]):
            q = d[step][key]/1e6
            v = y+.019-k*.038
            text(.275,v,name,11,False,'right')
            fig.add_artist(plt.Rectangle((.29,v-.011),q*.246,.022,color=color,transform=fig.transFigure))
            text(.30+q*.246,v,f'{q:.2f}',11,True,'left')
    text(.5,.076,'Overlap counts extra claims beyond the first at each site. Rock can thicken or move in a collision, so the change in footprint differs from the change in mass.',10)
    text(.5,.036,'Müller et al. (2019) plates and ocean ages   /   Experimental mask informed by Scotese & Wright (2018) PALEOMAP, regridded under CC BY 4.0',10)
    fig.savefig(OUT/'overlap.png',dpi=110)
    plt.close(fig)


if __name__ == '__main__':
    main()
