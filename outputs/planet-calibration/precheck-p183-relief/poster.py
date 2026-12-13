"""Compare each matched mantle future with and without the starting draw."""
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
from matplotlib.patches import Patch
import numpy as np
from scripts.earth_history import COLORS, code, projection, read_earth
from scripts.earth_start import terrain
from history import OUT,equirect_nodes,reduce_grid
from planet_grid.sphere_graph import CubeSphere
from prior import label


def poster():
    ink = '#17344b'
    fig = plt.figure(figsize=(14,12),facecolor='#faf8f3')
    mask,i,j = projection(360)
    palette = matplotlib.colors.to_rgba_array(COLORS)
    index = equirect_nodes(CubeSphere(217),720)

    def text(x,y,s,size=11,bold=False,ha='left',color=ink):
        fig.text(x,y,s,color=color,fontsize=size,weight='bold' if bold else 'normal',ha=ha,va='center')

    def panel(x,y,z):
        image = np.zeros((*mask.shape,4))
        image[mask] = palette[code(z[i,j])]
        ax = fig.add_axes([x-.161,y,.322,.188])
        ax.imshow(image,interpolation='nearest')
        ax.set_axis_off()
        a = terrain(z)
        text(x,y-.013,f"{a['land_pct']:.1f}% land   ·   {a['median_m']:.0f} m median   ·   "
             f"{a['bands_pct_land'][0]:.1f}% low   ·   {a['above_1km_pct_land']:.1f}% high",10.4,True,'center')

    text(.039,.955,'One starting map, three mantle futures',23,True)
    text(.04,.914,'Earth at 210 Ma    /    40 million years of prescribed motion from the connected coastline experiment',13)
    text(.042,.854,'Reconstructed Earth',14,True)
    panel(.203,.65,read_earth(210))
    text(.405,.855,'What changes across the columns?',14,True)
    text(.405,.798,'The left run fits the starting crust to a mantle that includes a random field.\nThe right run omits that first draw. Both retain earlier slabs and hotspots.\nEach row uses the same later random field in both runs.',12)
    text(.405,.713,'All six runs keep the same amount of water. The maps below show how\nstrongly the results depend on the later field, even with identical motions.',12)
    text(.405,.652,'Low and high are shares of land at 0–200 m and above 1,000 m.',11,True)
    for k in (0,1):
        text(.336+.416*k,.585,['Random background at start','Mean background at start'][k],15,True,
             'center',['#a14c24','#007367'][k])
    for d in range(3):
        y = .395-.225*d
        # Keep the same map aspect as the reconstruction in the available height.
        text(.086,y+.09,f'Future {d+1}',13,True,'center')
        for k in (0,1):
            with np.load(OUT/label('attached',bool(k),d)/'210.npz') as f:
                z = reduce_grid(f['current_z'].astype(np.float32)[index],4)
            panel(.336+.416*k,y,z)
    bands = ['≤ −4 km','−4 to −2','−2 to −0.2','Shelf','0–200 m','200–500','0.5–1 km','1–2','2–4','>4 km']
    fig.legend(handles=[Patch(color=c,label=l) for c,l in zip(COLORS,bands,strict=True)],loc='center',
               bbox_to_anchor=(.5,-.115),ncol=10,columnspacing=1.3,handlelength=1.4,fontsize=11,frameon=False,labelcolor=ink)
    text(.5,-.144,'Scotese & Wright (2018) PALEOMAP, regridded and coloured under CC BY 4.0    /    Müller et al. (2019, 2022) plate histories',10,False,'center')
    fig.savefig(OUT/'futures.png',dpi=110,bbox_inches='tight',pad_inches=.32)
    plt.close(fig)


if __name__=='__main__':
    poster()
