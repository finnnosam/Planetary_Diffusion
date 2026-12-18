"""Present-day geoid maps use the same metre scale throughout."""
import numpy as np
import rasterio
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
from matplotlib.colors import LinearSegmentedColormap
from flow245 import OUT, PARTIAL, L, prod, rms, mf
from budget244 import OBS
from planet_grid.paths import DATA

INK = '#142f42'
BLUE = '#2a6585'
RUST = '#b55736'


def main():
    fig = plt.figure(figsize=(13,6.45))
    def label(x,y,s,size=10,**kw):
        fig.text(x,y,s,fontsize=size,color=INK,**kw)
    label(.047,.917,'Deep mantle flow weakens the gravity signal and shifts its peaks',19,weight='bold')
    label(.047,.86,'Present-day geoid height in metres   /   EGM2008 with the Chambat correction   /   Spherical harmonic degrees 2–8',11)
    obs = OBS['chambat']
    with rasterio.open(DATA/'etopo/ETOPO1_Bed_c_geotiff.tif') as f:
        land = f.read(1,out_shape=(360,720),resampling=rasterio.enums.Resampling.average)>0
    lon = np.arange(-179.75,180,.5)
    lat = np.arange(89.75,-90,-.5)
    p,t = np.meshgrid(np.radians(lon),np.radians(lat))
    xyz = np.stack([np.cos(t)*np.cos(p),np.cos(t)*np.sin(p),np.sin(t)],axis=-1).reshape(-1,3)
    cmap = LinearSegmentedColormap.from_list('geoid',['#194368','#569cb7','#faf8ef','#e5a05f','#91301e'])
    for i,(tag,name) in enumerate([('earth','Earth'),('control','Original sinking law'),('coupled','3D mantle flow')]):
        left = .047+.311*i
        ax = fig.add_axes([left,.445,.285,.285])
        if tag=='earth':
            n = obs
        else:
            with np.load(OUT/tag/'loads.npz') as f:
                n = PARTIAL.geoid(f['loads'])
        a = mf.synthesis(n*((L>=2)&(L<=8)),31,xyz).reshape(360,720)
        im = ax.imshow(a,cmap=cmap,vmin=-110,vmax=110,extent=(-180,180,-90,90))
        ax.contour(lon,lat,land.astype(float),[.5],linewidths=.32,colors='#172736',alpha=.68)
        ax.axis('off')
        label(left,.758,name,13,weight='bold')
        label(left,.397,f'{rms(n):.1f} m RMS',12,weight='bold')
        if tag!='earth':
            r = prod(obs,n)/(rms(n)*rms(obs))
            label(left+.105,.397,f'Pattern correlation  {r:.2f}',10)
            label(left,.352,f'Gravity fit   {1-(rms(n-obs)/rms(obs))**2:+.3f}',11)
    cax = fig.add_axes([.047,.302,.271,.021])
    fig.colorbar(im,cax=cax,orientation='horizontal',ticks=[-110,-55,0,55,110],extend='both')
    cax.tick_params(colors=INK,labelsize=9,length=2)
    label(.047,.175,'How to read the maps',12,weight='bold')
    label(.047,.119,'Blue marks geoid lows and rust marks highs. Each model uses the same plate motions, local trench rule and water inventory.',10.5)
    label(.047,.071,'The 42 Myr trial reconstructs earlier mantle flow from confirmed burials. A gravity fit of 1 is perfect. The project target is 0.5.',10.5)
    fig.savefig(OUT/'geoid.png',dpi=140)
    plt.close(fig)


if __name__=='__main__':
    main()
