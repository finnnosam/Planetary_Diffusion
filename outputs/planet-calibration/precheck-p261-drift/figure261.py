"""Signed deep density in the same map frame."""
from run261 import OUT,np,R,RADII
from score261 import observed,band,columns

from figure245 import INK,plt
from global256 import synth
from audit259 import DATA
from matplotlib.colors import LinearSegmentedColormap
import rasterio


def main():
    fig = plt.figure(figsize=(13.6,6.65))
    def label(x,y,s,size=11,**kw):
        fig.text(x,y,s,color=INK,size=size,**kw)
    label(.04,.909,'Why the deep tropical Atlantic comes out too dense',20,weight='bold')
    label(.041,.843,'Today   /   1,700–2,500 km depth   /   Local slab supply   /   Density anomaly integrated over depth, million kg/m²')
    with rasterio.open(DATA/'etopo/ETOPO1_Bed_c_geotiff.tif') as f:
        land = f.read(1,out_shape=(360,720),resampling=rasterio.enums.Resampling.average)>0
    cmap = LinearSegmentedColormap.from_list('signed',['#1b557c','#8dbacd','#fbf9f1','#de9875','#91361f'])
    z = (R-RADII)/1e3
    def col(name):
        if name=='Smean2':
            depth,fast,slow = observed('smean2')
            return band(depth,fast+slow),columns(depth,fast+slow)['atl']
        with np.load(OUT/(name+'.npz')) as f:
            return band(z,f['x'][0]),columns(z,f['x'][0])['atl']
    cases = [('Smean2','Seismic estimate'),('local-open-kinematic-1','Fixed descent'),
             ('local-open-stokes-1','Coupled motion'),('localbasal-open-stokes-1','Basal drift suppressed')]
    for i,(name,title) in enumerate(cases):
        x = .043+.237*i
        a = fig.add_axes([x,.293,.212,.428])
        v,mean = col(name)
        v[0] = 0.
        u = np.roll(synth(v,360),360,axis=1)/1.e6
        la = np.degrees(np.arcsin(np.polynomial.legendre.leggauss(360)[0][::-1]))
        mesh = a.pcolormesh(np.arange(720)/2-180,la,u,cmap=cmap,vmin=-5,vmax=5,shading='auto')
        a.contour(np.arange(720)*.5-179.75,89.75-np.arange(360)*.5,land,[.5],colors=INK,linewidths=.58)
        a.add_patch(plt.Rectangle((-60,0),60,30,fill=False,ec='#21282c',lw=1.9))
        a.set(xlim=(-115,20),ylim=(-25,72),xticks=[],yticks=[])
        a.spines[:].set_visible(False)
        label(x,.755,title,12,weight='bold')
        label(x,.239,f'Box mean    {mean:+.2f}',11,weight='bold')
    cb = fig.colorbar(mesh,cax=fig.add_axes([.32,.158,.36,.019]),orientation='horizontal',extend='both')
    cb.outline.set_visible(False)
    cb.ax.tick_params(length=0,labelsize=9,colors=INK)
    label(.042,.05,'The box spans 60°W–0° and 0–30°N. Suppressing sideways motion below 2,500 km is a diagnostic. The coupled solver retains it.',10)
    fig.savefig(OUT/'atlantic.png',dpi=125)


if __name__=='__main__':
    main()
