"""Prescribed Earth source budgets and the gravity limit for the deep heat reservoir."""
from audit266 import OUT,read,np
from figure245 import plt,INK,BLUE,RUST

GREEN = '#22775c'
GOLD = '#a56516'


def main():
    fig,(a,b) = plt.subplots(1,2,figsize=(14,6.4),gridspec_kw=dict(width_ratios=[1,1]))
    fig.subplots_adjust(left=.105,right=.963,top=.73,bottom=.265,wspace=.52)
    def label(x,y,s,size=10,**kw):
        fig.text(x,y,s,size=size,color=INK,**kw)
    label(.04,.914,'Returning cold material offsets the deep Pacific heat signal',19,weight='bold')
    label(.041,.855,'Two prescribed Earth histories   /   500 Ma starts   /   15 TW net core heat   /   Present-day comparisons',11)
    for ax,title in [(a,'South Pacific density at 1,700–2,500 km'),(b,'Gravity fit with fixed cold loads')]:
        ax.spines[['top','right','left']].set_visible(False)
        ax.spines['bottom'].set_color('#aabebe')
        ax.tick_params(length=0,pad=6,colors=INK)
        ax.set_title(title,color=INK,loc='left',pad=23,size=12,weight='bold')
        ax.set_axisbelow(True)
        ax.grid(axis='x',color='#e2eaea')
    def dots(ax,values,y,color):
        ax.plot([min(values),max(values)],[y,y],lw=2,color=color)
        ax.scatter(values,[y]*len(values),s=37,color=color,zorder=3)
    a.set(yticks=range(5),yticklabels=['Seismic','Total','Younger slabs','Older slabs','Core heat'],
          xlim=(-11.4,13.2),ylim=(-.45,4.65),xticks=[-10,-5,0,5,10])
    a.axvline(0,c=INK,lw=.8)
    a.set_xlabel('Density anomaly (kg/m³)',color=INK,labelpad=9)
    a.text(-11,4.68,'Lighter',color=INK,size=9)
    a.text(12.6,4.68,'Denser',color=INK,ha='right',size=9)
    data = [r for r in read(OUT/'regions.csv') if r['age']=='0' and r['band']=='deep']
    for i,source in enumerate(('total','young','old','heat'),1):
        for case,color,dy in [('control',BLUE,.13),('finer',RUST,-.13)]:
            dots(a,[float(r['pacific']) for r in data if r['source']==source and r['case']==case],i+dy,color)
    dots(a,[float(r['pacific']) for r in data if r['case']=='seismic'],0,GREEN)
    b.set(yticks=range(4),yticklabels=['Any deep position','Same depth','Uniform flux','Control'],
          xlim=(.16,.54),ylim=(-.43,3.54),xticks=[.2,.3,.4,.5])
    b.set_xlabel('Variance reduction, degrees 2–8',color=INK,labelpad=9)
    b.axvline(.50,c=GREEN,lw=1.5,ls='--')
    b.text(.494,3.58,'Target',size=9,color=GREEN,ha='right')
    b.axhline(1.5,c='#b2c3c3',lw=.8)
    b.text(.17,1.65,'Simulated',size=9,color=INK)
    b.text(.17,1.18,'Upper limits for the control',size=9,color=GOLD)
    scores = read(OUT/'scores.csv')
    for case,i,color in [('control',3,BLUE),('finer',2,RUST)]:
        dots(b,[float(r[k]) for r in scores if r['case']==case for k in ('chambat','nakiboglu')],i,color)
    bounds = [r for r in read(OUT/'ceiling.csv') if r['case']=='control' and r['region']=='deep']
    for suffix,i in [('',1),('_radial',0)]:
        dots(b,[float(r[k+suffix]) for r in bounds for k in ('chambat','nakiboglu')],i,GOLD)
    label(.041,.131,'Blue shows heat-limited contact. Orange shows uniform flux with 1,024 heat markers per step. Green shows Smean2 and S40RTS.')
    label(.041,.084,'Left    The three contributions add to the total. Slabs are grouped by burial before or since 250 Ma. The box spans 180–120°W and 30°S–0°.')
    label(.041,.037,'Right    Gold bounds allow the control’s heat below 1,700 km to move freely at each depth or throughout that interval. Both gravity reductions are shown.')
    fig.savefig(OUT/'heat.png',dpi=110)


if __name__=='__main__':
    main()
