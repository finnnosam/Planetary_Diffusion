"""Paired gravity controls and geographic attribution."""
from run260 import OUT,np
from states259 import read
from figure245 import INK,BLUE,RUST,plt
from planet_grid.paths import DATA
import rasterio
from matplotlib.colors import LinearSegmentedColormap


def main():
    cases = read(OUT/'deep.csv')
    places = read(OUT/'places.csv')
    fig = plt.figure(figsize=(13.4,6.25),facecolor='white')
    def label(x,y,s,size=11,**kw):
        fig.text(x,y,s,color=INK,size=size,**kw)
    label(.042,.91,'The position of deep density anomalies limits the gravity fit',20,weight='bold')
    label(.043,.845,'Prescribed Earth today    /    Change only the 1,700–2,500 km layer    /    EGM2008 geoid, degrees 2–8')
    label(.044,.744,'Fraction of geoid variance explained',13,weight='bold')
    ax = fig.add_axes([.195,.24,.27,.45])
    ax.spines[:].set_visible(False)
    ax.set_xlim(.18,.70)
    ax.set_xticks([.2,.3,.4,.5,.6,.7])
    ax.grid(axis='x',color='#d9e3e5',lw=.7)
    ax.tick_params(length=0,pad=8,colors=INK)
    ax.set_ylim(-.55,4.55)
    ax.set_yticks(range(5),['Seismic layer','Pattern only','Strength only','Best single gain','Simulation'])
    ax.axvline(.5,ls='--',color=INK,lw=1.3)
    ax.text(.507,4.46,'Target',color=INK,fontsize=9)
    for name,color,offset in [('P',BLUE,.115),('T',RUST,-.115)]:
        for j,key in enumerate(('both','pattern','amplitude','scalar','start')):
            v = [float(r[key]) for r in cases if r['law']==name]
            ax.plot([min(v),max(v)],[j+offset]*2,lw=4,solid_capstyle='round',color=color)
            ax.scatter(np.mean(v),j+offset,s=36,color=color,edgecolor='white',linewidth=.7,zorder=4)
    fig.text(.06,.118,'●   Flow resistance',color=BLUE,weight='bold')
    fig.text(.23,.118,'●   Phase equilibrium',color=RUST,weight='bold')
    label(.535,.744,'Where the seismic layer improves the fit',13,weight='bold')
    m = fig.add_axes([.535,.26,.414,.44])
    vals = np.array([float(r['total']) for r in places]).reshape(-1,6,6).mean(0)
    cmap = LinearSegmentedColormap.from_list('gain',[RUST,'#f7f7ef','#136454'])
    mesh = m.imshow(np.roll(vals,3,axis=1),origin='lower',extent=(-180,180,-90,90),
                    cmap=cmap,vmin=-.045,vmax=.045,aspect='auto',interpolation='nearest')
    with rasterio.open(DATA/'etopo/ETOPO1_Bed_c_geotiff.tif') as f:
        land = f.read(1,out_shape=(360,720),resampling=rasterio.enums.Resampling.average)>0
    m.contour(np.arange(720)*.5-179.75,89.75-np.arange(360)*.5,land,[.5],colors=INK,linewidths=.47)
    m.add_patch(plt.Rectangle((-60,0),60,30,fill=False,ec='#e7ad39',lw=2))
    m.set_xticks([])
    m.set_yticks([])
    m.spines[:].set_visible(False)
    cb = fig.colorbar(mesh,cax=fig.add_axes([.583,.207,.316,.018]),orientation='horizontal',
                      ticks=[-.04,-.02,0,.02,.04])
    cb.outline.set_visible(False)
    cb.ax.tick_params(length=0,labelsize=9,colors=INK)
    label(.549,.109,'Mean contribution to the change in explained variance',10)
    label(.044,.035,'Ranges and means use both slab histories, both seismic estimates and both gravity corrections. Gold outlines the tropical North Atlantic.',9.7)
    fig.savefig(OUT/'deep.png',dpi=135)


if __name__=='__main__':
    main()
