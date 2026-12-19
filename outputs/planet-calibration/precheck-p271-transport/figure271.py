"""Show the causal contrasts and both input histories."""
from base271 import OUT,CODES,read,np
from figure245 import plt,BLUE,RUST,INK


def plot():
    fig,axes = plt.subplots(2,2,figsize=(13.6,9.2))
    fig.subplots_adjust(left=.137,right=.945,bottom=.106,top=.812,hspace=.59,wspace=.51)
    def label(x,y,t,size=11,**kw):
        fig.text(x,y,t,size=size,color=INK,**kw)
    label(.041,.94,'Deep mantle tests   /   Where the slab pulse spreads',21,weight='bold')
    label(.042,.893,'Prescribed Earth   ·   Same 81 Ma Izanagi pulse, without thermal diffusion   ·   Separate 500 Myr gravity and flow tests')
    a,b,c,d = axes.ravel()
    for ax,title in zip(axes.ravel(),['Cold deficit erased at the core','Vertical spread of the pulse today',
                             'Gravity fit with different starting conditions','Deep flow under grid refinement']):
        ax.set_title(title,loc='left',size=13,weight='bold',pad=13,color=INK)
        ax.set_axisbelow(True)
        ax.spines[:].set_visible(False)
        ax.tick_params(length=0,pad=6,colors=INK,labelsize=10)
        ax.grid(axis='x' if ax in (b,c) else 'y',color='#dbe6e9')
    wall = read(OUT/'wall.csv')
    for case,col,t in [('exact',INK,'Exact'),('52','#bd5d33','52 layers'),('104',BLUE,'104 layers'),
                       ('marker','#94438f','Markers')]:
        u = [r for r in wall if r['method']==('52' if case=='exact' else case)]
        x = [float(r['year']) for r in u]
        y = [100*float(r['exact' if case=='exact' else 'absorbed']) for r in u]
        a.plot(x,y,'o' if case=='marker' else '.-',ms=6 if case=='marker' else 8,
               mfc='none' if case=='marker' else col,color=col,label=t,lw=1.8)
    a.set_xscale('log')
    a.set_xticks([1,10,50,100,500],['1','10','50','100','500'])
    a.set_ylim(0,82)
    a.set_yticks([0,20,40,60,80],['0%','20%','40%','60%','80%'])
    a.set_xlabel('Time since release in stationary mantle (Myr)',color=INK,labelpad=6)
    a.legend(loc='upper left',frameon=False,fontsize=9,ncol=2)
    scores = read(OUT/'scores.csv')
    palette = [('local',BLUE,-.14,'Local losses'),('earth',RUST,.14,'Reconstructed trenches')]
    for code,col,dy,name in palette:
        pure = read(OUT/f'{code}-pure.csv')
        def width(kind,n):
            return float(next(r['width'] for r in pure if r['ma']=='0' and r['kind']==kind
                              and int(r['n'])==n and r['nz']!='104'))
        def score(case,n,k):
            return float(next(r[k] for r in scores if r['code']==code and int(r['n'])==n and r['case']==case))
        xs = [width('original1',0),width('snapped',48),width('cells',48),width('cells',32)]
        ys = [score(case,48,'chambat') for case in ('control','basal','once','twice')]
        for ax,vals,offset,fmt in [(b,xs,9,'.0f'),(c,ys,.012,'.3f')]:
            for i,v in enumerate(vals):
                ax.hlines(i+dy,0,v,lw=2.5,color=col)
                ax.plot(v,i+dy,'o',ms=5,color=col)
                ax.text(v+offset,i+dy,format(v,fmt),color=col,fontsize=9,va='center')
        ns = [32,48,56]
        d.plot(ns,[score('control',n,'flow') for n in ns],'-o',lw=2.2,ms=6,color=col,label=name)
    b.set_yticks(range(4),['Original markers','Snapped to 48 rings','Cells · 48 rings','Cells · 32 rings'])
    b.set_xlim(0,385)
    b.set_xlabel('Standard deviation of depth (km)',color=INK,labelpad=6)
    c.set_yticks(range(4),['Control','Basal layer','250 Myr spin-up','500 Myr spin-up'])
    c.set_xlim(0,.54)
    c.axvline(.50,color=INK,ls='--',lw=1)
    c.text(.50,-.62,'Target',color=INK,ha='center',size=9)
    c.set_xlabel('EGM2008 · Chambat variance reduction at 48 rings',color=INK,labelpad=6)
    for ax in (b,c):
        ax.set_ylim(3.5,-.56)
    d.axhline(0,color=INK,ls='--',lw=1)
    d.set_xticks(ns)
    d.set_ylabel('Equatorward speed (mm/year)',color=INK,labelpad=6)
    d.set_xlabel('Control grid · latitude rings',color=INK,labelpad=6)
    handles,names = d.get_legend_handles_labels()
    fig.legend(handles,names,frameon=False,loc='upper right',bbox_to_anchor=(.95,.887),ncol=2,fontsize=10)
    label(.043,.024,'The wall test uses a stationary 100 km cold layer. The pulse test prescribes velocities. Gravity and flow come from coupled volume exchange.',10)
    fig.savefig(OUT/'tests.png',dpi=125)


if __name__=='__main__':
    plot()
