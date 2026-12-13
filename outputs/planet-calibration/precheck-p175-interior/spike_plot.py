"""Show the geographic consequences of assigning four donors to one receiving cell."""
import numpy as np
from matplotlib.patches import Patch, Circle

from spike import CENTER
from support_plot import DEST, OUT, PAPER, INK, ACTUAL, FIXED, text, plt, matplotlib, COLORS, code
from planet_grid.fields import nearest_nodes
from planet_grid.sphere_graph import CubeSphere
from planet_tectonics.graphops import nearest_label


def contributors(d,g):
    h = d['weld89_thick']
    j = h.argmax()
    pull = d['weld89_pull']
    lab = np.where((pull>0)&(d['weld89_before'][2]>0),np.arange(g.size),-1)
    near,_ = nearest_label(lab,g.nbr,g.dist)
    v = d['prior_material']
    a = v[(v[:,2]==89)&(v[:,5]>0)]
    src = a[:,3].astype(int)
    world = a[:,4].astype(int)
    rows = a[(near[src]==j)&((d['prior_plate'][world]==89)|(src==j))]
    val = (rows[:,0]@g.area[rows[:,3].astype(int)])/pull[j]
    np.testing.assert_allclose(val,h[j],rtol=1e-10)
    np.testing.assert_allclose(d['read_thick'][CENTER],h[j],rtol=1e-6)
    print('recipient, area, donors, share',j,pull[j]/1e6,rows[:,3],val)
    return rows


def plot():
    g = CubeSphere(217)
    d = np.load(OUT/'spike50.npz')
    original = np.load(OUT/'original-50.npz')
    parallel = np.load(OUT/'parallel-50.npz')
    a = contributors(d,g)
    u = g.xyz[CENTER]
    east = np.cross([0,0,1],u)
    east /= np.linalg.norm(east)
    north = np.cross(u,east)
    x,y = np.meshgrid(np.arange(-450,450,2),np.arange(450,-450,-2))
    xyz = u+(east*x.ravel()[:,None]+north*y.ravel()[:,None])*1e3/g.radius
    node = nearest_nodes(g,xyz/np.linalg.norm(xyz,axis=1)[:,None]).reshape(x.shape)
    palette = matplotlib.colors.to_rgba_array(COLORS)
    fig = plt.figure(figsize=(15,9.4),facecolor=PAPER)
    text(fig,.04,.927,'How a plate merger produced an 11.7 km summit',24,True)
    text(fig,.04,.88,'At 50 Ma, four columns were assigned to one cell. Two adjacent map cells then read the entire '
         'column. The surface solver cut both peaks in one step.',12)
    ax = fig.add_axes([.052,.61,.43,.215],facecolor=PAPER)
    vals = [*a[:,0]/1000,d['read_thick'][CENTER]/1000,d['final_thick'][CENTER]/1000]
    ax.bar([0,1,2,3,4.8,6.4],vals,color=[INK]*4+[ACTUAL,FIXED],width=.76)
    for j,z in zip([0,1,2,3,4.8,6.4],vals):
        ax.text(j,z+5,f'{z:.1f}',ha='center',color=INK,weight='bold',fontsize=12)
    ax.set_ylim(0,205)
    ax.set_xticks([1.5,4.8,6.4],['Original columns','After merger','Final'])
    ax.set_yticks([])
    ax.set_title('Crust thickness (km)',loc='left',color=INK,fontsize=14,weight='bold',pad=1)
    ax.spines[:].set_visible(False)
    ax.tick_params(colors=INK,length=0,labelsize=11,pad=6)
    text(fig,.545,.82,'Elevation at the summit location',15,True)
    for i,(name,key) in enumerate([('Previous map at 51 Ma','prior_z'),('Before erosion','before_z'),
                                    ('After erosion, before rebalancing','erode_z'),('Final map at 50 Ma','z')]):
        h = d[key][CENTER]/1000
        text(fig,.545,.772-i*.05,name,13)
        text(fig,.865,.772-i*.05,f'{h:.2f} km',13,True,c=ACTUAL if i in (1,3) else INK)
    text(fig,.04,.516,'The same 900 km area at 50 Ma',15,True)
    text(fig,.04,.474,'Both cases use the same starting material and prescribed rotations. The second case keeps '
         'retiring plates on separate grids for one step.',12)
    for i,src in enumerate((original,parallel)):
        for j,k in enumerate(('before','final')):
            x0 = .04+.235*(2*i+j)
            c = FIXED if i else ACTUAL
            label = ('Separate grids' if i else 'Standard merger')+('  /  final' if j else '  /  before erosion')
            text(fig,x0+.107,.424,label,11,True,True,c)
            ax = fig.add_axes([x0,.125,.214,.282])
            ax.imshow(palette[code(src[k][node])],interpolation='nearest')
            ax.add_patch(Circle((225,225),31,ec='white',lw=3,fill=False))
            ax.add_patch(Circle((225,225),31,ec=INK,lw=1.2,fill=False))
            ax.axis('off')
            text(fig,x0+.107,.098,f"Centre   {src[k][CENTER]/1e3:.2f} km",12,True,True,c)
    bands = ['≤ −4 km','−4 to −2','−2 to −0.2','Shelf','0–200 m','200–500','0.5–1 km','1–2','2–4','>4 km']
    fig.legend(handles=[Patch(color=c,label=k) for c,k in zip(COLORS,bands)],loc='center',
               bbox_to_anchor=(.5,.046),ncol=10,frameon=False,labelcolor=INK,fontsize=11,columnspacing=1.1)
    DEST.mkdir(exist_ok=True)
    fig.savefig(DEST/'spike.png',dpi=105)
    plt.close(fig)


if __name__=='__main__':
    plot()
