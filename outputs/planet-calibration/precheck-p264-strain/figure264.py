"""Compare starting histories with the same gravity operator and the same heat budget."""
from pulse264 import OUT,read,np
from figure245 import plt,INK,BLUE,RUST


def main():
    fig,(a,b) = plt.subplots(1,2,figsize=(13.8,6.25),gridspec_kw=dict(width_ratios=[1.08,1]))
    fig.subplots_adjust(left=.08,right=.967,top=.73,bottom=.245,wspace=.58)
    def label(x,y,s,size=10,**kw):
        fig.text(x,y,s,fontsize=size,color=INK,**kw)
    label(.04,.912,'The inherited mantle weakens the equatorward pulse',19,weight='bold')
    label(.041,.853,'Two prescribed Earth histories   /   Identical plate input since 250 Ma within each pair   /   15 TW net core heat',11)
    for ax,title in [(a,'North–south flow at 2,700 km depth'),(b,'Present gravity fit')]:
        ax.spines[['top','right','left']].set_visible(False)
        ax.spines['bottom'].set_color('#aabebe')
        ax.tick_params(length=0,pad=6,colors=INK)
        ax.set_title(title,color=INK,loc='left',pad=16,size=12,weight='bold')
        ax.set_axisbelow(True)
    a.grid(axis='y',color='#e3e9e9')
    a.axhline(0,color=INK,lw=1)
    a.set(xlim=(200,-7),ylim=(-4,15),xticks=np.arange(0,201,25))
    a.set_xlabel('Million years ago',color=INK,labelpad=9)
    a.set_ylabel('Equatorward speed (mm/year)',color=INK,labelpad=9)
    for code,color in [('local',BLUE),('earth',RUST)]:
        for case,style in [('original','-'),('older','--')]:
            data = read(OUT/case/(code+'.csv'))
            a.plot([float(r['age']) for r in data],[float(r['net']) for r in data],ls=style,lw=2.2,c=color)
    a.plot([0,0],[4.35,4.60],lw=6,color='#367963',solid_capstyle='round')
    a.text(0,7.4,'Seismic range today',ha='right',va='center',color='#367963',size=9)
    a.plot([0,0],[5.1,6.7],lw=.8,color='#367963')
    a.text(196,-2.55,'Poleward',color=INK,size=9)
    a.text(194,13.5,'250 Ma start',color=INK,size=10)
    a.text(124,3.3,'500 Ma start',color=INK,size=10)
    b.grid(axis='x',color='#e3e9e9')
    b.axvline(0,color=INK,lw=1)
    b.axvline(.50,color='#367963',lw=1.6,ls='--')
    b.text(.49,5.48,'Target',ha='right',color='#367963',size=9)
    b.set(yticks=range(6),yticklabels=['Fixed mean · 500 Ma','Stiff slabs · 500 Ma','Radial · 500 Ma',
                                    'Fixed mean · 250 Ma','Stiff slabs · 250 Ma','Radial · 250 Ma'],
          xlim=(-.105,.56),ylim=(-.48,5.85))
    b.set_xlabel('Variance reduction, degrees 2–8',color=INK,labelpad=9)
    rows = read(OUT/'scores.csv')
    for i,case in enumerate(('balanced','inherited','older','normalized','full','original')):
        for code,color,dy,shape in [('local',BLUE,.125,'o'),('earth',RUST,-.125,'s')]:
            r, = [v for v in rows if v['case']==case and v['code']==code]
            x,y = float(r['chambat']),float(r['nakiboglu'])
            b.plot([x,y],[i+dy]*2,c=color,lw=1.5)
            b.scatter([x,y],[i+dy]*2,s=35,marker=shape,facecolors=[color,'white'],edgecolors=color,zorder=3)
    label(.042,.114,'Blue shows local supply and orange shows reconstructed supply. The green mark uses present seismic densities in the same radial flow calculation.')
    label(.042,.069,'Left    Degree two, order zero at 45° latitude. Solid lines start at 250 Ma. Dashed lines include the previous 250 million years.')
    label(.042,.024,'Right    Filled and open marks use the Chambat and Nakiboglu gravity corrections. Fixed mean preserves the original mean viscosity at each depth.')
    fig.savefig(OUT/'pulse.png',dpi=110)


if __name__=='__main__':
    main()
