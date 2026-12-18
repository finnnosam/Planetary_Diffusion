"""Compare the applied gravity fields and coincident 40 Ma to present sites."""
import numpy as np
from weak246 import OUT, OLD, PARTIAL, L, prod, rms, mf, OBS
from compare246 import read
from figure245 import INK, BLUE, RUST, plt, LinearSegmentedColormap, rasterio, DATA


def main():
    fig = plt.figure(figsize=(13.6,8.1))
    def label(x,y,s,size=10,**kw):
        fig.text(x,y,s,fontsize=size,color=INK,**kw)
    label(.045,.938,'How much does a stiffer deep mantle improve prescribed Earth?',19,weight='bold')
    label(.045,.891,'Present-day geoid height  /  degrees 2–8  /  identical local trench rule and fixed water inventory',11)
    obs = OBS['chambat']
    with rasterio.open(DATA/'etopo/ETOPO1_Bed_c_geotiff.tif') as f:
        land = f.read(1,out_shape=(360,720),resampling=rasterio.enums.Resampling.average)>0
    lon = np.arange(-179.75,180,.5)
    lat = np.arange(89.75,-90,-.5)
    p,t = np.meshgrid(np.radians(lon),np.radians(lat))
    xyz = np.stack([np.cos(t)*np.cos(p),np.cos(t)*np.sin(p),np.sin(t)],axis=-1).reshape(-1,3)
    cmap = LinearSegmentedColormap.from_list('geoid',['#194368','#569cb7','#faf8ef','#e5a05f','#91301e'])
    with np.load(OLD/'coupled'/'loads.npz') as f,np.load(OUT/'applied.npz') as a:
        maps = [('Earth  /  EGM2008',obs),('Previous mantle flow',PARTIAL.geoid(f['loads'])),
                ('Mean viscosity at each depth',a['n'])]
    for i,(name,n) in enumerate(maps):
        left = .045+.312*i
        ax = fig.add_axes([left,.574,.286,.243])
        a = mf.synthesis(n*((L>=2)&(L<=8)),31,xyz).reshape(360,720)
        im = ax.imshow(a,cmap=cmap,vmin=-110,vmax=110,extent=(-180,180,-90,90))
        ax.contour(lon,lat,land.astype(float),[.5],linewidths=.32,colors='#172736',alpha=.68)
        ax.axis('off')
        label(left,.83,name,12,weight='bold')
        if i:
            r = prod(obs,n)/(rms(n)*rms(obs))
            label(left,.53,f'Gravity fit  {1-(rms(n-obs)/rms(obs))**2:+.3f}     Pattern correlation  {r:.2f}',10)
    cax = fig.add_axes([.045,.551,.26,.015])
    fig.colorbar(im,cax=cax,orientation='horizontal',ticks=[-110,-55,0,55,110],extend='both',format='%d m')
    cax.tick_params(colors=INK,labelsize=9,length=2)
    label(.045,.442,'What changes the gravity fit?',13,weight='bold')
    label(.045,.406,'Stress effects at fixed slab locations, by depth',10)
    label(.52,.442,'Did the same lowlands rise or sink?',13,weight='bold')
    label(.52,.406,'Change relative to sea level since 40 Ma, in metres',10)
    def panel(rect,names):
        ax = fig.add_axes(rect)
        ax.set_yticks(np.arange(len(names)),labels=names)
        ax.invert_yaxis()
        ax.tick_params(colors=INK,length=0,pad=7,labelsize=9.5)
        ax.spines[:].set_visible(False)
        ax.set_axisbelow(True)
        ax.grid(axis='x',color='#e1e7eb')
        ax.axvline(0,color=INK,lw=.75)
        return ax
    bands = [r for r in read(OUT/'depth.csv') if r['field']=='mean' and r['source']=='local']
    ax = panel([.154,.156,.299,.218],[f"{r['top']}–{r['bottom']} km" for r in bands])
    v = [float(r['chambat']) for r in bands]
    ax.barh(np.arange(4),v,height=.54,color=[BLUE if x>0 else RUST for x in v])
    ax.set_xlim(-.045,.185)
    ax.set_xticks([0,.05,.10,.15])
    for i,x in enumerate(v):
        ax.text(max(0,x)+.004,i,f'{x:+.3f}',va='center',fontsize=9,color=INK)
    rows = [r for r in read(OUT/'paired-lowlands.csv') if r['mode']=='raw']
    names = [r['region'] for r in rows if r['run']=='mean']
    ax = panel([.635,.156,.32,.218],names)
    ax.set_xlim(-225,205)
    for i,(run,key,color,legend) in enumerate([('mean','earth',INK,'PALEOMAP'),('flow','relative',RUST,'Previous flow'),
                                              ('mean','relative',BLUE,'Layer mean')]):
        y = np.arange(len(names))+(i-1)*.19
        v = [float(r[key]) for r in rows if r['run']==run]
        ax.scatter(v,y,color=color,s=37,label=legend,marker=['D','o','s'][i])
    ax.legend(loc='upper center',bbox_to_anchor=(.46,-.17),ncol=3,frameon=False,fontsize=9,handletextpad=.24)
    label(.045,.077,'Gravity fit uses the Chambat correction. The target is +0.5.',9.5)
    label(.045,.041,'Depth contributions use fixed supply. Maps and moving sites use the coupled 42 Myr replay. Site changes use raw elevations.',9.5)
    fig.savefig(OUT/'viscosity.png',dpi=118)
    plt.close(fig)


if __name__=='__main__':
    main()
