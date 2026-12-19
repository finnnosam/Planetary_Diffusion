"""Separate transport accuracy from physical agreement."""
from score267 import read,OUT,np
from figure245 import plt,INK,BLUE,RUST

GREEN = '#20735d'


def main():
    fig,(a,b) = plt.subplots(1,2,figsize=(14,6.35),gridspec_kw=dict(width_ratios=[.87,1.1]))
    fig.subplots_adjust(left=.127,right=.967,top=.735,bottom=.254,wspace=.69)
    def label(x,y,s,size=10,**kw):
        fig.text(x,y,s,size=size,color=INK,**kw)
    label(.04,.913,'Smoother mantle transport reduces volume error',19,weight='bold')
    label(.041,.855,'Prescribed Earth   /   Two slab histories   /   500 Ma starts   /   15 TW net core heat',11)
    for ax,title in [(a,'Uniform material after 100 Myr'),(b,'Present gravity fit')]:
        ax.spines[['top','right','left']].set_visible(False)
        ax.spines['bottom'].set_color('#aabebe')
        ax.tick_params(length=0,pad=6,colors=INK)
        ax.set_title(title,color=INK,loc='left',pad=22,size=12,weight='bold')
        ax.set_axisbelow(True)
        ax.grid(axis='x',color='#e2eaea')
    a.set(yticks=range(4),yticklabels=['Smooth midpoint','Linear midpoint','Linear flux','Original bins'],
          xlim=(0,.5),ylim=(-.6,3.6),xticks=np.arange(0,.51,.1))
    a.set_xlabel('RMS concentration error (%)',color=INK,labelpad=9)
    for i,case in enumerate(('smooth','midpoint','stream','bins')):
        rows = read(OUT/f'uniform-{case}-262144-1.csv')
        v = 100*float(rows[-1]['rms'])
        a.barh(i,v,height=.45,color=GREEN if i==0 else '#7493a9')
        a.text(v+.013,i,f'{v:.3f}',color=INK,va='center',size=10)
    a.axvline(100*float(rows[0]['rms']),color=INK,lw=1,ls=':')
    b.set(yticks=range(5),yticklabels=['Smooth + displacement','Smooth midpoint','Linear midpoint','Linear flux','Original bins'],
          xlim=(.15,.535),ylim=(-.52,4.7))
    b.axvline(.50,color=GREEN,lw=1.6,ls='--')
    b.text(.492,4.43,'Target',size=9,color=GREEN,ha='right')
    b.set_xlabel('Variance reduction, degrees 2–8',color=INK,labelpad=9)
    rows = read(OUT/'scores.csv')
    for i,test in enumerate(('exchange','smooth','midpoint','stream','control')):
        for code,color,dy in [('local',BLUE,.13),('earth',RUST,-.13)]:
            r, = [v for v in rows if v['code']==code and v['case']==test]
            values = [float(r[k]) for k in ('chambat','nakiboglu')]
            b.plot(values,[i+dy]*2,c=color,lw=1.8)
            b.scatter(values,[i+dy]*2,edgecolors=color,facecolors=[color,'white'],s=34,zorder=3)
    label(.041,.133,'Left    A closed circulation carries 262,144 tracers. The dotted line shows the initial sampling error across 64 equal-volume cells.')
    label(.041,.087,'Right    Blue is local slab supply and orange is reconstructed supply. Filled and open marks show the Chambat and Nakiboglu gravity reductions.')
    label(.041,.041,'Displacement adds a volume source where each descending slab first enters the free mantle. The smooth method keeps both velocity components continuous.')
    fig.savefig(OUT/'transport.png',dpi=110)


if __name__=='__main__':
    main()
