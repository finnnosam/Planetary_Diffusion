"""Matched regional gravity measurements and the separate core heat budget."""
import numpy as np
from profiles247 import OUT, L, OBS, mf, rms, kernels, places
from compare247 import read, archive
from figure245 import INK, BLUE, RUST, plt, LinearSegmentedColormap, rasterio, DATA
from matplotlib.patches import Rectangle

TEAL = '#208070'
GOLD = '#b57a16'


def main():
    fig = plt.figure(figsize=(14,8.25))
    def label(x,y,s,size=10,**kw):
        fig.text(x,y,s,fontsize=size,color=INK,**kw)
    label(.044,.937,'Core heat changes the geoid but leaves the Pacific high too weak',19,weight='bold')
    label(.044,.891,'Present-day geoid height in metres   /   degrees 2–8   /   Chambat correction   /   250 Myr of prescribed local-contact history',11)
    obs = OBS['chambat']
    with rasterio.open(DATA/'etopo/ETOPO1_Bed_c_geotiff.tif') as f:
        land = f.read(1,out_shape=(360,720),resampling=rasterio.enums.Resampling.average)>0
    lon = np.arange(-179.75,180,.5)
    lat = np.arange(89.75,-90,-.5)
    p,t = np.meshgrid(np.radians(lon),np.radians(lat))
    xyz = np.stack([np.cos(t)*np.cos(p),np.cos(t)*np.sin(p),np.sin(t)],axis=-1).reshape(-1,3)
    cmap = LinearSegmentedColormap.from_list('geoid',['#194368','#569cb7','#faf8ef','#e5a05f','#91301e'])
    def thermal(mode):
        with np.load(OUT/'thermal'/f'local-{mode}-48-1-1-8.npz') as f:
            return f['y'][0]
    with np.load(archive('sh08','local').with_suffix('.npz')) as f:
        old = kernels('sh08')[1].geoid(f['x'])
    maps = [('Earth  /  EGM2008',obs),('Previous slab flow',old),('Isothermal core  /  sh08',thermal('core'))]
    for i,(name,n) in enumerate(maps):
        left = .044+.312*i
        ax = fig.add_axes([left,.58,.286,.244])
        a = mf.synthesis(n*((L>=2)&(L<=8)),31,xyz).reshape(360,720)
        im = ax.imshow(a,cmap=cmap,vmin=-110,vmax=110,extent=(-180,180,-90,90))
        ax.contour(lon,lat,land.astype(float),[.5],linewidths=.32,colors='#172736',alpha=.72)
        for x,y in [(120,-25),(50,-30)]:
            ax.add_patch(Rectangle((x,y),50,40,ec=INK,lw=1.35,fill=False))
        ax.axis('off')
        label(left,.834,name,12,weight='bold')
        if i:
            label(left,.546,f'Gravity fit  {1-(rms(n-obs)/rms(obs))**2:+.3f}       RMS height  {rms(n):.1f} m',10)
    cax = fig.add_axes([.044,.563,.266,.015])
    fig.colorbar(im,cax=cax,orientation='horizontal',ticks=[-110,-55,0,55,110],extend='both',format='%d m')
    cax.tick_params(colors=INK,labelsize=9,length=2)
    label(.044,.45,'Heat entering the mantle from the core',13,weight='bold')
    label(.044,.409,'Terawatts over time, with the present estimate marked at right',10)
    label(.54,.45,'Mean geoid height inside each box',13,weight='bold')
    label(.54,.409,'Area-weighted metres, with both boxes on the same scale',10)
    def panel(rect):
        ax = fig.add_axes(rect)
        ax.spines[:].set_visible(False)
        ax.tick_params(colors=INK,length=0,pad=6,labelsize=9.5)
        ax.set_axisbelow(True)
        return ax
    ax = panel([.07,.17,.407,.21])
    ax.grid(axis='y',color='#d9e3e7')
    ax.set_xlim(250,-8)
    ax.set_ylim(0,70)
    ax.set_yticks([0,15,30,45,60])
    ax.set_xticks([250,200,150,100,50,0],['250 Ma','200','150','100','50','Today'])
    for mode,color,text in [('core',RUST,'sh08'),('passive',BLUE,'Passive heat'),('core_plateau',TEAL,'Stiff base')]:
        rows = read(OUT/'thermal'/f'local-{mode}-48-1-1-8.csv')
        ax.plot([float(r['t']) for r in rows],[float(r['power']) for r in rows],lw=2,color=color,label=text)
    ax.scatter([0],[15],s=35,c=INK,marker='D',zorder=4,label='Earth')
    opts = dict(loc='upper center',bbox_to_anchor=(.5,-.16),frameon=False,fontsize=9.5,
                columnspacing=1.3,handletextpad=.45)
    ax.legend(ncol=4,**opts)
    ax = panel([.665,.17,.286,.21])
    ax.grid(axis='x',color='#d9e3e7')
    ax.axvline(0,color=INK,lw=.75)
    cases = [obs,old,thermal('core'),thermal('core_plateau'),thermal('flux')]
    ax.set_yticks(np.arange(5),['Earth','Previous slab flow','Isothermal core','Stiff base','Fixed 15 TW'])
    ax.set_ylim(4.5,-.5)
    ax.set_xlim(-37,100)
    for offset,key,color,marker,text in [(-.09,'pacific',TEAL,'o','Western Pacific'),(.09,'indian',GOLD,'s','Indian Ocean')]:
        x = [places(n)[key] for n in cases]
        ax.scatter(x,np.arange(5)+offset,s=38,color=color,marker=marker,label=text,zorder=3)
    ax.legend(ncol=2,**opts)
    label(.044,.039,'The stiff-base test extends peak lower-mantle viscosity to the core. Passive heat moves with the flow but supplies no buoyancy.',10)
    fig.savefig(OUT/'basal.png',dpi=115)
    plt.close(fig)


if __name__=='__main__':
    main()
