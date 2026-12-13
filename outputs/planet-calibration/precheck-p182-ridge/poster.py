"""Map the same collision zone and the global tradeoffs on the prescribed histories."""
import json
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
from matplotlib.patches import Circle, Patch
import numpy as np
from planet_grid.fields import nearest_nodes
from scripts.earth_history import COLORS, code, projection
from compare import grid
from measure import footprint
from ridge import OUT, CubeSphere, read_earth

INK = '#18364c'
PAPER = '#faf8f3'
NAMES = ('Earth','forward','attached')
ACCENTS = (INK,'#ac4526','#007363')


def closeup(g,point):
    d = g.xyz[point]
    east = np.cross([0.,0.,1.],d)
    east /= np.linalg.norm(east)
    north = np.cross(d,east)
    x,y = np.meshgrid(*[np.arange(-599,600,2)*1000/g.radius]*2)
    r = np.hypot(x,y)
    p = np.cos(r)[...,None]*d + np.sinc(r/np.pi)[...,None]*(x[...,None]*east+y[...,None]*north)
    return nearest_nodes(g,p.reshape(-1,3)).reshape(r.shape)


def poster():
    g = CubeSphere(217)
    point,near = footprint(g)
    local = closeup(g,point)
    scores = json.loads((OUT/'scores.json').read_text())
    fig = plt.figure(figsize=(14,12),facecolor=PAPER)

    def text(x,y,s,size=11,bold=False,ha='left',color=INK):
        fig.text(x,y,s,ha=ha,va='center',fontsize=size,color=color,weight='bold' if bold else 'normal')

    text(.037,.958,'How an extra landmass built a ridge',23,True)
    text(.038,.919,'221 million years ago    /    Same 1,200 km window in both runs. The circle marks 100 km around the earlier peak.',12)
    palette = matplotlib.colors.to_rgba_array([*COLORS,'#ce5b32','#751c43'])
    for j,name in enumerate(NAMES[1:]):
        x = .175+j*.295
        with np.load(OUT/name/'z221.npz') as f:
            z = f['z']
        ax = fig.add_axes([x-.128,.558,.256,.299])
        band = code(z[local]) + (z[local]>6000) + (z[local]>8850)
        ax.imshow(palette[band],extent=(-600,600,-600,600),origin='lower',interpolation='nearest')
        ax.set_axis_off()
        for color,w in [('white',3),(INK,1.4)]:
            ax.add_patch(Circle((0,0),100,fc='none',ec=color,lw=w))
        text(x,.88,['Motion check','Motion + land connection'][j],14,True,'center',ACCENTS[j+1])
        text(x,.536,f"Highest in circle   {z[near].max():,.0f} m",12,True,'center')
    text(.645,.88,'Collision volume near the ridge',14,True)
    text(.645,.85,'Delivered within the circle over three steps',10.5)
    earlier = json.loads((OUT/'delivery.json').read_text())['forward']['total']
    later = scores['attached']['ridge']['total']
    for k,(vol,color) in enumerate(zip((earlier,later),ACCENTS[1:])):
        y = .804-.046*k
        bar = fig.add_axes([.645,y,.203*vol/earlier,.024])
        bar.set_facecolor(color)
        bar.set_xticks([]); bar.set_yticks([])
        bar.spines[:].set_visible(False)
        text(.858,y+.012,f'{vol:,.0f} km³',11,True)
    text(.645,.713,'The starting rule',13,True)
    text(.645,.658,'Both runs check initial plate velocities for\ncollisions. The second also requires new land\nto connect to existing dry continental crust\non the same plate.',11)
    text(.645,.58,'Water volume and plate motions are identical.',10.5,True)
    bands = ['≤ −4','−4 to −2','−2 to −0.2','Shelf','0–0.2','0.2–0.5','0.5–1','1–2','2–4','4–6','6–8.85','>8.85 km']
    fig.legend(handles=[Patch(color=c,label=l) for c,l in zip(palette,bands,strict=True)],loc='center',
               bbox_to_anchor=(.5,.492),ncol=12,columnspacing=1.2,handlelength=1.25,fontsize=10,frameon=False,labelcolor=INK)
    mask,i,j = projection(330)
    for col,(name,label) in enumerate(zip(NAMES,['Reconstructed Earth','Motion check','Motion + land connection'])):
        x = .203+.31*col
        text(x,.45,label,14,True,'center',ACCENTS[col])
        for r,t in enumerate((250,210)):
            y = .257-.208*r
            if col==0:
                text(.026,y+.086,f'{t}\nMa',11,True,'center')
            z = read_earth(t) if name=='Earth' else grid(name,t)
            image = np.zeros((*mask.shape,4))
            image[mask] = palette[code(z[i,j])+(z[i,j]>6000)+(z[i,j]>8850)]
            ax = fig.add_axes([x-.146,y,.292,.17])
            ax.set_axis_off()
            ax.imshow(image,interpolation='nearest')
            s = scores['attached' if name=='Earth' else name]['frames'][str(t)]['1']['Earth' if name=='Earth' else 'model']['raw']
            text(x,y-.012,f"{s['land_pct']:.1f}% land   /   Median {s['median_m']:.0f} m   /   {s['bands_pct_land'][0]:.1f}% low",10.5,True,'center')
    text(.5,.011,'Low land is 0–200 m.   /   Scotese & Wright (2018) PALEOMAP, regridded and coloured under CC BY 4.0   /   Müller et al. (2019, 2022) plate histories',9,False,'center')
    fig.savefig(OUT/'ridge.png',dpi=115)
    plt.close(fig)


if __name__=='__main__':
    poster()
