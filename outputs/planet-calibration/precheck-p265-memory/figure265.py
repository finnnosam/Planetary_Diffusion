"""Deep density and gravity tests, paired across both supplies and seismic estimates."""
from history265 import OUT,read,np
from figure245 import plt,INK,BLUE,RUST

GREEN = '#20735d'


def main():
    fig,(a,b) = plt.subplots(1,2,figsize=(14,6.4),gridspec_kw=dict(width_ratios=[1,1.08]))
    fig.subplots_adjust(left=.137,right=.969,top=.729,bottom=.245,wspace=.51)
    def label(x,y,s,size=10,**kw):
        fig.text(x,y,s,size=size,color=INK,**kw)
    label(.04,.916,'The largest gravity error comes from below 1,700 km',19,weight='bold')
    label(.041,.854,'500 Ma starts    /    Prescribed Earth    /    Present-day comparison with Smean2, S40RTS and EGM2008',11)
    for ax,title in ((a,'Contribution to deep flow'),(b,'Gravity fit after substituting seismic density')):
        ax.spines[['top','right','left']].set_visible(False)
        ax.spines['bottom'].set_color('#aabebe')
        ax.tick_params(length=0,pad=6,colors=INK)
        ax.set_title(title,color=INK,loc='left',pad=20,size=12,weight='bold')
        ax.set_axisbelow(True)
        ax.grid(axis='x',color='#e3e9e9')
    a.axvline(0,color=INK,lw=.9)
    a.set(yticks=range(4),yticklabels=['2,500–2,891 km','1,700–2,500 km','650–1,700 km','300–650 km'],
          xlim=(-5,5),ylim=(-.5,3.55))
    a.set_xlabel('Equatorward speed at 2,700 km (mm/year)',color=INK,labelpad=9)
    layers = read(OUT/'layers.csv')
    for i,band in enumerate(('base','deep','middle','upper')):
        for dy,keys,color in ((.13,('local','earth'),BLUE),(-.13,('smean2','s40rts'),GREEN)):
            values = [float(r['flow']) for r in layers if r['code'] in keys and r['band']==band
                      and r['start'] in ('0','500') and r['seed']!='265']
            assert len(values)==2
            a.plot(values,[i+dy]*2,lw=2,color=color)
            a.scatter(values,[i+dy]*2,c=color,s=32,zorder=3)
    a.text(-4.95,3.56,'Poleward',color=INK,size=9)
    a.text(4.95,3.56,'Equatorward',color=INK,size=9,ha='right')
    b.axvline(.50,color=GREEN,lw=1.6,ls='--')
    b.text(.494,5.53,'Target',size=9,color=GREEN,ha='right')
    b.set(xlim=(.06,.59),ylim=(-.52,5.8),yticks=range(6),
          yticklabels=['Degrees 2–8','Degree 2 only','Pattern only','Strength only','650–1,700 km','Unchanged'])
    b.set_xlabel('Variance reduction, degrees 2–8',color=INK,labelpad=9)
    rows = read(OUT/'sensitivity.csv')
    mid = read(OUT/'replace.csv')
    for i,test in enumerate(('common','two','pattern','amplitude','middle','none')):
        if test in ('middle','none'):
            cases = [r for r in mid if r['mode']=='long' and r['bands']==test]
        else:
            cases = [r for r in rows if r['start']=='500' and r['test']==test]
        assert len(cases)==4
        for dy,key,color in ((.12,'chambat',BLUE),(-.12,'nakiboglu',RUST)):
            values = np.array([float(r[key]) for r in cases])
            b.plot([values.min(),values.max()],[i+dy]*2,c=color,lw=1.9)
            b.scatter(values,[i+dy]*4,c=color,s=25,zorder=3)
    b.axhline(3.51,color='#bdcaca',lw=.8)
    label(.041,.112,'Left    Blue marks show the two simulated histories. Green marks show the same flow calculation with seismic density at each depth.')
    label(.041,.069,'Right    Blue shows Chambat and orange shows Nakiboglu. The bottom four tests substitute density below 1,700 km at fixed plate histories.')
    label(.041,.026,'Only the complete degree 2–8 substitution below 1,700 km clears both gravity targets in all four comparisons shown.')
    fig.savefig(OUT/'memory.png',dpi=110)


if __name__=='__main__':
    main()
