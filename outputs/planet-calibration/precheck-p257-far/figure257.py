"""Deep signed columns in the same regional frame and units."""
import numpy as np
from run257 import OUT,PRIOR,mf
from global256 import observed
from figure245 import DATA,rasterio,plt,LinearSegmentedColormap,INK


def main():
    lon = np.arange(-129.75,10.,.5)
    lat = np.arange(-9.75,70.,.5)
    x,y = np.meshgrid(np.radians(lon),np.radians(lat))
    xyz = np.stack([np.cos(x)*np.cos(y),np.sin(x)*np.cos(y),np.sin(y)],axis=-1).reshape(-1,3)
    with rasterio.open(DATA/'etopo/ETOPO1_Bed_c_geotiff.tif') as f:
        land = f.read(1,out_shape=(360,720),resampling=rasterio.enums.Resampling.average)>0
    fig = plt.figure(figsize=(12,8.5))
    def text(x,y,value,size,**kw):
        fig.text(x,y,value,fontsize=size,color=INK,**kw)
    text(.064,.936,'The model places dense material too far east',20,weight='bold')
    text(.064,.885,'Present-day density anomaly summed from 1,700 to 2,500 km depth. The box marks the tropical Atlantic sector.',11)
    cmap = LinearSegmentedColormap.from_list('signed',['#184671','#4383b4','#f9f7ed','#dc8854','#8e271e'])
    for j,(key,title) in enumerate([('local','Prescribed Earth'),('EEE','Mapped reconstruction'),
                                     ('smean2','Smean2 seismic estimate'),('s40rts','S40RTS seismic estimate')]):
        if j<2:
            with np.load(PRIOR/f'{key}-control/final.npz') as f:
                z,a = f['z'],f['full'][:-8]
        else:
            z,b,c = observed(key)
            a = b+c
        v = a[(z>=1700)&(z<2500)].sum(0)
        v[0] = 0.
        field = mf.synthesis(v,31,xyz).reshape(x.shape)/1.e6
        ax = fig.add_axes([.067+.471*(j%2),.523-.374*(j//2),.406,.295])
        im = ax.pcolormesh(lon,lat,field,shading='auto',cmap=cmap,vmin=-6,vmax=6)
        ax.contour(np.arange(-179.75,180,.5),np.arange(89.75,-90,-.5),land,[.5],colors=INK,linewidths=.55)
        ax.plot([-60,0,0,-60,-60],[0,0,30,30,0],color='white',lw=3)
        ax.plot([-60,0,0,-60,-60],[0,0,30,30,0],color=INK,lw=1.25)
        ax.set_xticks([-120,-90,-60,-30,0],['120°W','90°W','60°W','30°W','0°'])
        ax.set_yticks([0,30,60],['0°','30°N','60°N'])
        ax.set(xlim=(-130,10),ylim=(-10,70))
        ax.tick_params(colors=INK,labelsize=9,length=2)
        ax.set_title(title,loc='left',fontsize=12,weight='bold',pad=7,color=INK)
    cb = fig.colorbar(im,cax=fig.add_axes([.235,.067,.53,.017]),orientation='horizontal',extend='both')
    cb.ax.tick_params(colors=INK,labelsize=9)
    cb.set_label('Column anomaly in millions of kg/m²',color=INK,fontsize=10)
    text(.125,.066,'Less dense',10)
    text(.798,.066,'Denser',10)
    fig.savefig(OUT/'atlantic.png',dpi=125)
    plt.close(fig)


if __name__=='__main__':
    main()
