"""Compare deep columns and the diagnosed transport on shared scales."""
import numpy as np
from replay248 import OUT,path
from compare247 import read
from figure245 import plt,INK,RUST,BLUE,DATA,rasterio,LinearSegmentedColormap


def main():
    fig = plt.figure(figsize=(14.4,8.1))
    def text(x,y,s,size=10,**kw):
        fig.text(x,y,s,fontsize=size,color=INK,**kw)
    text(.045,.936,'The deep North American anomaly sits too far east in the model',19,weight='bold')
    text(.045,.886,'Present-day positive density anomaly at 1,700–2,500 km   /   mass per unit surface area   /   diamonds mark regional centroids',11)
    stats = {r['name']:r for r in read(OUT/'sector.csv')}
    with rasterio.open(DATA/'etopo/ETOPO1_Bed_c_geotiff.tif') as f:
        land = f.read(1,out_shape=(720,1440),resampling=rasterio.enums.Resampling.average)>0
    lon,lat = np.arange(-179.875,180,.25),np.arange(89.875,-90,-.25)
    cmap = LinearSegmentedColormap.from_list('column',['#f8f5e9','#eed399','#db8847','#a34327','#59293c'])
    with np.load(OUT/'sector.npz') as files:
        for i,(name,title) in enumerate([('smean2','Smean2'),('s40rts','S40RTS'),
                                         ('local_empty','Start at 250 Ma'),('local_aligned','Start at 500 Ma')]):
            a = stats[name]
            left = .045+i*.232
            ax = fig.add_axes([left,.596,.211,.211])
            im = ax.imshow(files[name]/1e6,origin='lower',extent=(-120,-20,15,55),aspect='auto',
                           cmap=cmap,vmin=0,vmax=8)
            ax.contour(lon,lat,land.astype(float),[.5],linewidths=.45,colors=INK,alpha=.68)
            ax.scatter([float(a['lon'])],[float(a['lat'])],marker='D',s=52,color=INK,edgecolor='white',lw=1.2)
            ax.set(xlim=(-120,-20),ylim=(15,55))
            ax.set_xticks([-110,-90,-70,-50,-30],[f'{v}°W' for v in (110,90,70,50,30)])
            ax.set_yticks([20,35,50],['20°N','35°N','50°N'] if not i else [])
            ax.spines[:].set_visible(False)
            ax.tick_params(length=0,colors=INK,labelsize=8.5)
            text(left,.826,title,12,weight='bold')
            text(left,.53,f"Centre  {-float(a['lon']):.1f}°W     West of 70°W  {100*float(a['west_share']):.0f}%",10)
    cax = fig.add_axes([.045,.472,.245,.014])
    fig.colorbar(im,cax=cax,orientation='horizontal',ticks=[0,2,4,6,8],extend='max')
    cax.tick_params(colors=INK,labelsize=9,length=2)
    text(.31,.464,'million kg/m²     •     All four maps use the same colour scale and modern coastline.',10)
    text(.045,.377,'What drove the eastward motion?',13,weight='bold')
    text(.045,.338,'Projected kilometres for Farallon material buried 100–124 Ma',10)
    text(.562,.377,'Does older history improve the deep pattern?',13,weight='bold')
    text(.562,.338,'Correlation with the signed seismic response, degrees 2–8',10)
    def panel(rect,labels):
        ax = fig.add_axes(rect)
        ax.spines[:].set_visible(False)
        ax.set_yticks(range(len(labels)),labels)
        ax.invert_yaxis()
        ax.tick_params(length=0,labelsize=9.5,colors=INK,pad=5)
        ax.set_axisbelow(True)
        ax.grid(axis='x',color='#dce3e7')
        return ax
    ax = panel([.159,.127,.312,.174],['Loads above 1,700 km','Loads below 1,700 km','Return flow','Diffusion'])
    opts = dict(loc='upper center',bbox_to_anchor=(.5,-.2),ncol=2,frameon=False,fontsize=9.5)
    for i,(name,title,color) in enumerate([('local','Prescribed Earth',RUST),('earth','Reconstructed trenches',BLUE)]):
        row = next(r for r in read(path(name,'empty')/'drift.csv') if r['selection']=='matched' and r['lo']=='100')
        vals = [sum(float(row[k]) for k in keys.split()) for keys in
                ('pending upper middle','deep base','return','diffusion')]
        y = np.arange(4)+(i-.5)*.33
        ax.barh(y,vals,height=.3,color=color,label=title)
        for v,j in zip(vals,y):
            ax.text(v+9,j,f'{v:.0f}' if v>=1 else '<1',color=INK,va='center',fontsize=8.5)
    ax.set_xlim(0,825)
    ax.legend(**opts)
    ax = panel([.69,.127,.252,.174],['250 Ma','350 Ma','500 Ma','500 Ma, rotated'])
    rows = read(OUT/'seismic.csv')
    ax.axvline(0,lw=.9,color=INK)
    for i,(model,title,color) in enumerate([('smean2','Smean2',RUST),('s40rts','S40RTS',BLUE)]):
        vals = [float(next(r['corr'] for r in rows if r['source']=='local' and r['case']==case
                       and r['start']==str(start) and r['model']==model and r['kind']=='signed'
                       and r['part']=='net' and r['hi']=='8' and r['degree']=='8'))
                for case,start in [('empty',500),('aligned',350),('aligned',500),('rotated',500)]]
        ax.scatter(vals,np.arange(4)+(i-.5)*.29,label=title,color=color,marker='os'[i],s=36)
    ax.set_xlim(-.3,.75)
    ax.legend(**opts)
    text(.045,.018,'The maps include all positive anomalies. Seismic estimates cannot identify a specific slab or burial date. The motion chart uses only matched material that reaches the depth band.',9.5)
    fig.savefig(OUT/'farallon.png',dpi=113)
    plt.close(fig)


if __name__=='__main__':
    main()
