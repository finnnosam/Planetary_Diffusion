"""Paired regional and global views. Run after earth272, trenches272 and izanagi272."""
from base272 import OUT, read, np
from figure245 import plt, INK, BLUE, RUST
from matplotlib.colors import LinearSegmentedColormap

SERIES = [('smean2','Smean2',INK),('s40rts','S40RTS','#648099'),
          ('local','Local supply',RUST),('earth','Trench supply','#0b8276')]


def style(ax,title):
    ax.set_title(title,loc='left',weight='bold',color=INK,size=12,pad=13)
    ax.set_axisbelow(True)
    ax.spines[:].set_visible(False)
    ax.tick_params(length=0,pad=6,colors=INK,labelsize=10)
    ax.grid(axis='y',color='#dfebec')


def main():
    fig,axes = plt.subplots(2,2,figsize=(13,8.8))
    fig.subplots_adjust(left=.083,right=.958,bottom=.123,top=.799,hspace=.61,wspace=.31)
    fig.text(.05,.935,'Izanagi  /  Where the mantle signal lands',size=21,weight='bold',color=INK)
    fig.text(.05,.89,'Present density relative to the spherical mean   ·   Degrees 2–8   ·   35–55°N   ·   Simulations use Superbee at 56 rings',color=INK,size=11)
    a,b,c,d = axes.ravel()
    bands = read(OUT/'bands.csv')
    for ax,key,title in [(a,'china','Under northern China and Mongolia  ·  100–120°E'),
                         (b,'east','Farther east  ·  120–140°E')]:
        style(ax,title)
        for i,(code,label,color) in enumerate(SERIES):
            y = [float(r[key]) for r in bands if r['code']==code and
                 (r['method']=='seismic' or r['method']=='superbee' and r['n']=='56')]
            ax.bar(np.arange(3)+.197*(i-1.5),y,.17,color=color,label=label)
        ax.axhline(0,color=INK,lw=.9)
        ax.set_xticks(np.arange(3),['1,000–2,000','1,700–2,500','2,500–2,891'])
        ax.set_xlabel('Depth range (km)',labelpad=6,color=INK)
        ax.set_ylim(-3.1,15.5)
        ax.set_yticks([0,5,10,15])
    a.set_ylabel('Density anomaly (kg/m³)',color=INK)
    fig.legend(*a.get_legend_handles_labels(),ncol=4,frameon=False,loc='center',bbox_to_anchor=(.505,.85))
    style(c,'81 Ma pulse  ·  Mean depth today')
    style(d,'Global flow at 2,700 km  ·  Positive is equatorward')
    delays = read(OUT/'delays.csv')
    gravity = read(OUT/'gravity.csv')
    c.axhspan(1000,2000,color='#ecf0ee',zorder=0)
    for code,label,color in SERIES[2:]:
        for far,fmt in [(False,'o-'),(True,'s--')]:
            values = [float(r['depth']) for r in delays if r['code']==code and r['n']=='56'
                      and (float(r['offset'])>1000)==far]
            c.plot(range(3),values,fmt,color=color,lw=2,ms=5)
        for method,fmt in [('minmod','s--'),('superbee','o-')]:
            values = [float(r['flow']) for r in gravity if r['code']==code and
                      r['method']==method and r['nz']=='52']
            d.plot([32,48,56],values,fmt,lw=2,color=color,ms=5)
    c.set_xticks(range(3),['Free release','Wait until 70 Ma','Wait 20 Myr'])
    c.set_xlim(-.18,2.18)
    c.set_ylim(3000,400)
    c.set_ylabel('Depth (km)',color=INK)
    c.set_xlabel('Solid  412 km inland     /     Dashed  1,600 km inland',color=INK,labelpad=8)
    d.axhline(0,color=INK,lw=.9)
    d.set_xticks([32,48,56],['32 rings','48 rings','56 rings'])
    d.set_ylabel('Speed (mm/year)',color=INK)
    d.set_xlabel('Solid  Superbee     /     Dashed  minmod',color=INK,labelpad=8)
    fig.text(.05,.028,'The shaded depth range comes from a regional seismic interpretation. The passive pulse has no measured burial age counterpart.',size=10,color=INK)
    fig.savefig(OUT/'comparison.png',dpi=120)
    plt.close(fig)


def global_view():
    table = read(OUT/'time-depth.csv')
    fig,axes = plt.subplots(2,2,figsize=(12,8.4),sharex=True,sharey=True)
    fig.subplots_adjust(left=.096,right=.905,bottom=.138,top=.825,wspace=.1,hspace=.26)
    fig.text(.051,.935,'Which ancient trenches overlie dense mantle today?',size=20,color=INK,weight='bold')
    fig.text(.051,.89,'Present density beneath reconstructed trenches minus the mean across ages at each depth. Dots mark the strongest match.',color=INK)
    cmap = LinearSegmentedColormap.from_list('anomaly',['#155174','#76b3c5','#faf8f0','#dd885d','#962e21'])
    for ax,(code,label,color) in zip(axes.ravel(),SERIES):
        model = code if code.startswith('s') else code+'-superbee-56'
        values = [float(r['value']) for r in table if r['name']==model and
                  float(r['minimum'])>0 and r['omit']=='False']
        a = np.array(values).reshape(20,17).T
        a -= a.mean(1,keepdims=True)
        style(ax,label+('  ·  seismic model' if model==code else '  ·  simulation'))
        ax.grid(False)
        im = ax.imshow(a,aspect='auto',extent=(5,205,2350,650),interpolation='nearest',
                       cmap=cmap,vmin=-.36,vmax=.36)
        ax.scatter((1+a.argmax(1))*10,np.arange(700,2301,100),s=16,facecolor=INK,lw=.7,edgecolor='white')
        ax.set_xticks([10,50,100,150,200])
        ax.set_yticks([700,1100,1500,1900,2300])
    for ax in axes[:,0]:
        ax.set_ylabel('Depth today (km)',color=INK)
    for ax in axes[1]:
        ax.set_xlabel('Trench age (Ma)',color=INK,labelpad=7)
    bar = fig.colorbar(im,cax=fig.add_axes([.926,.228,.014,.5]),extend='both')
    bar.set_label('Difference in units of global RMS',color=INK)
    fig.text(.05,.028,'Shared 1° trench cells   ·   Normal convergence above 11.1 mm/year   ·   Degrees 2–8   ·   100 km layers   ·   56 rings with Superbee',size=10,color=INK)
    fig.savefig(OUT/'trenches.png',dpi=120)


if __name__=='__main__':
    main()
    global_view()
