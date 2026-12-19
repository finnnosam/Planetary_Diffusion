"""Compare the geoid signal and sample both tomographies at the same model depths."""
from common263 import OUT,read
from figure245 import plt,INK,BLUE,RUST


def main():
    fig,(a,b) = plt.subplots(1,2,figsize=(13.6,6.25),gridspec_kw=dict(width_ratios=[1,1.05]))
    fig.subplots_adjust(left=.15,right=.958,top=.733,bottom=.25,wspace=.57)
    def label(x,y,s,size=10,**kw):
        fig.text(x,y,s,fontsize=size,color=INK,**kw)
    label(.04,.912,'Deep slab motion weakens the north–south gravity signal',19,weight='bold')
    label(.041,.854,'Present day   /   Both 250 Myr supply histories   /   Fixed final depths and surviving thermal anomalies',11)
    for ax,title in [(a,'Zonal geoid at degree two'),(b,'Seismic density beneath slab positions')]:
        ax.spines[['top','right','left']].set_visible(False)
        ax.spines['bottom'].set_color('#aabebe')
        ax.tick_params(length=0,pad=6,colors=INK)
        ax.set_title(title,color=INK,loc='left',pad=16,size=12,weight='bold')
        ax.grid(axis='x',color='#e3e9e9')
        ax.set_axisbelow(True)
        ax.axvline(0,color=INK,lw=1)
    values = {r['key']:float(r['zonal']) for r in read(OUT/'degree.csv')}
    a.set(yticks=range(4),yticklabels=['After transport','At entry directions','Seismic predictions','Earth gravity'],xlim=(-36,2),ylim=(-.5,3.6))
    a.set_xlabel('Signed geoid component (m)',color=INK,labelpad=9)
    green = '#367963'
    for i,keys in enumerate([('local9','earth9'),('local9_entry','earth9_entry'),('smean2','s40rts'),('chambat','nakiboglu')]):
        v = [values[k] for k in keys]
        for j,x in enumerate(v):
            col = (BLUE,RUST)[j] if i<2 else green
            a.scatter(x,i+(.115 if j==0 else -.115),color=col,s=44,marker='o' if j==0 else 's')
        center = max(v)+2 if i>=2 else min(v)-2
        a.text(center,i,' / '.join(f'{x:.1f}' for x in v),va='center',ha='left' if i>=2 else 'right',size=10,color=INK)
    data = read(OUT/'sites.csv')
    b.set(yticks=range(4),yticklabels=['Farallon – N. America','Phoenix – Australia','Phoenix – Africa','Izanagi – M. Okhotsk'],
          xlim=(-4.3,8),ylim=(-.5,3.6))
    b.set_xlabel('Density anomaly (kg/m³)',color=INK,labelpad=9)
    for i,pair in enumerate([9020101,9190801,9190701,9260380]):
        for j,code in enumerate(('local','earth')):
            for k,model in enumerate(('smean2','s40rts')):
                r, = [r for r in data if int(r['pair'])==pair and r['code']==code and r['model']==model
                      and r['scale']=='long' and r['lo']=='-1']
                y = i+(.14 if j==0 else -.14)+(.055 if k==0 else -.055)
                start,end = float(r['entry']),float(r['actual'])
                color = (BLUE,RUST)[j]
                b.plot([start,end],[y,y],color=color,lw=1.2,alpha=.65)
                b.scatter([start,end],[y,y],s=32,marker='o' if not j else 's',
                          facecolors=['white',color],edgecolors=color,zorder=3)
    label(.041,.112,'Blue circles show local supply. Orange squares show reconstructed supply. Green pairs show the two gravity corrections and two seismic predictions.')
    label(.041,.067,'Right panel    Open marks sample beneath 660 km entry directions. Filled marks sample beneath final positions. Each line uses one seismic model.')
    label(.041,.024,'Samples use degrees 2–8 and depths below 1,700 km. The seismic fields constrain present density. They do not identify individual ancient slabs.')
    fig.savefig(OUT/'drift.png',dpi=114)


if __name__=='__main__':
    main()
