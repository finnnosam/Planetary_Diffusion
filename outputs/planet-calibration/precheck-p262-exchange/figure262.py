"""Closest approach of returning material and signed present Atlantic columns."""
from wall262 import OUT,LIMIT,np
from score262 import inputs,read,atl,observed,columns
from figure245 import plt,INK,BLUE,RUST


def main():
    fig,(a,b) = plt.subplots(1,2,figsize=(13,6.2),gridspec_kw=dict(width_ratios=[1.1,1.]))
    fig.subplots_adjust(left=.075,right=.957,top=.735,bottom=.226,wspace=.5)
    def label(x,y,s,size=10,**kw):
        fig.text(x,y,s,fontsize=size,color=INK,**kw)
    label(.045,.91,'Most returning slabs beneath the tropical Atlantic miss the core',19,weight='bold')
    label(.046,.853,'Present day   /   1,700–2,500 km deep   /   Atlantic box from 60°W to 0° and 0° to 30°N',11)
    for ax,title in [(a,'How close did returning material get?'),(b,'How dense is the Atlantic column?')]:
        ax.spines[['top','right','left']].set_visible(False)
        ax.spines['bottom'].set_color('#b8c4c9')
        ax.tick_params(length=0,pad=6,colors=INK)
        ax.set_title(title,color=INK,loc='left',pad=16,size=12,weight='bold')
        ax.set_axisbelow(True)
    a.set(xlim=(0,391),ylim=(0,101),xticks=np.arange(0,400,50))
    a.grid(axis='y',color='#e3e9e9')
    a.set_ylabel('Cumulative mass share (%)',color=INK)
    a.set_xlabel('Closest approach to core (km)',color=INK,labelpad=9)
    a.axvline(41,color='#888888',lw=1)
    a.text(45,94,'Old exit depth',size=9,color=INK)
    b.set(xlim=(-2,3.1),ylim=(-.6,5.7),yticks=range(6),
          yticklabels=['Remove returns','15 TW limit','Uniform 15 TW','1,500 K wall','Cold loss only','Closed core'])
    b.set_xlabel('Density anomaly (million kg/m²)',color=INK,labelpad=9)
    b.grid(axis='x',color='#e3e9e9')
    b.axvline(0,color=INK,lw=1)
    obs = []
    for name in ('smean2','s40rts'):
        z,u,v = observed(name)
        obs.append(columns(z,u+v)['atl'])
    b.axvspan(*obs,color='#d1e8da')
    b.text(np.mean(obs),2.55,'Seismic estimates',ha='center',va='center',rotation=90,color='#235d44',size=10)
    for code,name,color,offset in [('local','Local',BLUE,.13),('earth','Reconstructed',RUST,-.13)]:
        with np.load(OUT/(code+'-limited-262-9-1-2048-open.npz')) as f:
            z = f['z']
            deep = (z>=1700.e3)&(z<2500.e3)&(f['maximum']>=2500.e3)
            gap = (LIMIT-f['maximum'])/1.e3
            kg = inputs(code)['mass'][f['ids']]
            for where,use,style in [('Atlantic',deep&atl(f['pos']),'-'),('Global',deep,'--')]:
                order = np.argsort(gap[use])
                w = kg[use][order]
                a.plot(gap[use][order],100*np.cumsum(w)/w.sum(),ls=style,c=color,lw=2,label=name+' · '+where)
        def match(r):
            return r['code']==code and r['law']=='open' and r['n']=='9' and r['seed']=='262'
        scores = {r['mode']:float(r['atl']) for r in read(OUT/'scores.csv') if match(r)}
        values = [float(r['atl']) for r in read(OUT/'changes.csv') if match(r)
                  and r['mode']=='limited' and r['change']=='noReturn']
        values += [scores[k] for k in ('limited','uniform','fixed','sink','closed')]
        b.scatter(values,np.arange(6)+offset,s=51,c=color,edgecolor='white',zorder=5,label=name)
    a.legend(frameon=False,loc='lower right',fontsize=9,labelcolor=INK)
    b.legend(frameon=False,loc='lower right',fontsize=9,labelcolor=INK)
    label(.045,.069,'Returns previously crossed 2,500 km. The left panel uses the 15 TW limit. Removing returns on the right holds their paths fixed.',10)
    label(.045,.029,'The shaded interval spans Smean2 and S40RTS. Both estimate a lighter column than any of these calculations.',10)
    fig.savefig(OUT/'exchange.png',dpi=115)


if __name__=='__main__':
    main()
