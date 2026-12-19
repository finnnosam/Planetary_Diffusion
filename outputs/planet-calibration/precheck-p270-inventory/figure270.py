"""Present-day basal slab concentrations and the paired gravity tests."""
from inventory270 import CODES, OUT, np, file, load, shell, mf, weights, read
from paths270 import FILTER
from figure245 import plt, INK, BLUE, RUST
from matplotlib.colors import LinearSegmentedColormap


def basal(code,loc):
    d,a,v = load(code,file(code,'coupled'))
    i = v['z']>=2800.e3
    ids = v['ids'][i]
    rock = weights(v['z'][i],d['mass'][ids],a[ids])[0]
    alm = mf.point_alm(v['pos'][i],rock*(4*np.pi/shell(2800,2891)),31)
    return mf._synthesis(alm*FILTER,31,loc,1)


def plot():
    fig = plt.figure(figsize=(13.5,8.6))
    def label(x,y,t,size=11,**kw):
        fig.text(x,y,t,color=INK,size=size,**kw)
    label(.05,.937,'Slab volume exceeds capacity just above the core',21,weight='bold')
    label(.05,.895,'Prescribed Earth today   /   Rock from surviving 95 km columns after compression   /   Depth 2,800–2,891 km')
    cmap = LinearSegmentedColormap.from_list('fraction',
            [(0,'#f4f8f7'),(.3,'#80c7ca'),(.61,'#164463'),(.625,'#fbc060'),(1,'#aa280e')])
    lon,lat = np.meshgrid(np.arange(-179.5,180),np.arange(-89.5,90))
    loc = np.ascontiguousarray(np.deg2rad(np.column_stack([(90-lat).ravel(),lon.ravel()%360])))
    for k,(code,title) in enumerate(zip(CODES,['Local plate losses','Reconstructed trenches'])):
        ax = fig.add_axes([.045+.48*k,.535,.43,.289],projection='mollweide')
        val = basal(code,loc).reshape(lon.shape)
        plot = ax.pcolormesh(np.linspace(-np.pi,np.pi,361),np.linspace(-np.pi/2,np.pi/2,181),
                             val,cmap=cmap,vmin=0,vmax=1.6,shading='flat')
        ax.contour(np.deg2rad(lon),np.deg2rad(lat),val,levels=[1.],colors='#73250e',linewidths=.8)
        ax.set_xticklabels([])
        ax.set_yticklabels([])
        ax.grid(color='white',lw=.45,alpha=.55)
        ax.spines['geo'].set_color('#78949d')
        ax.set_title(title,size=12,weight='bold',color=INK,pad=8)
    cb = fig.colorbar(plot,cax=fig.add_axes([.30,.483,.40,.014]),orientation='horizontal',
                      ticks=[0,.5,1,1.5])
    cb.outline.set_visible(False)
    cb.ax.set_xticklabels(['0%','50%','100% capacity','150%'])
    cb.ax.tick_params(length=0,colors=INK)
    a,b = fig.add_axes([.09,.121,.36,.24]),fig.add_axes([.633,.121,.316,.24])
    for ax,title in [(a,'Peak occupancy in the bottom 91 km'),(b,'Gravity fit after 500 Myr')]:
        ax.set_title(title,loc='left',size=13,weight='bold',color=INK,pad=14)
        ax.spines[:].set_visible(False)
        ax.tick_params(length=0,pad=6,colors=INK)
        ax.set_axisbelow(True)
    a.set_xlim(250,0)
    a.set_ylim(0,1.8)
    a.set_yticks([0,.5,1,1.5],['0%','50%','100%','150%'])
    a.set_xlabel('Millions of years ago',color=INK,labelpad=7)
    a.grid(axis='y',color='#dfebed')
    a.axhline(1,color=INK,ls='--',lw=1)
    b.set_xlim(0,.54)
    b.set_ylim(3.6,-.65)
    b.set_xlabel('Variance reduction against EGM2008 · Chambat',color=INK,labelpad=7)
    b.grid(axis='x',color='#dfebed')
    b.axvline(.5,color=INK,ls='--',lw=1)
    b.text(.5,-.73,'Target',ha='center',color=INK,fontsize=9)
    cases = ['coupled','add-48-52','exchange-48-52','exchange-32-52']
    b.set_yticks(range(4),['Saved markers','Additive · 48 rings','Exchange · 48 rings','Exchange · 32 rings'])
    for code,col,dy,title in [('local',BLUE,-.15,'Local'),('earth',RUST,.15,'Reconstructed')]:
        rows = [r for r in read(OUT/'resolved.csv') if r['code']==code and r['case']=='coupled'
                and r['lo']=='2800' and int(r['ma'])<=250]
        a.plot([float(r['ma']) for r in rows],[float(r['peak']) for r in rows],color=col,lw=2,label=title)
        scores = {r['case']:float(r['chambat']) for r in read(OUT/'scores.csv') if r['code']==code}
        for i,case in enumerate(cases):
            x = scores[case]
            b.hlines(i+dy,0,x,color=col,lw=2.5)
            b.plot(x,i+dy,'o',color=col,ms=5)
            b.text(x+.012,i+dy,f'{x:.3f}',color=col,size=9,va='center')
    a.legend(loc='lower left',frameon=False,ncol=2,fontsize=9)
    label(.05,.022,'Maps and history use a positive degree-30 average of saved markers. Exchange displaces mantle at release and keeps every cell within capacity.',10)
    fig.savefig(OUT/'capacity.png',dpi=135)


if __name__=='__main__':
    plot()
