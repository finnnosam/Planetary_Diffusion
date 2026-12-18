"""First passage and interior density profiles have distinct denominators."""
import numpy as np
from boundary252 import OUT, read
from figure245 import plt, INK, BLUE, RUST

TEAL = '#077766'
SAND = '#dce3e7'


def main():
    first = {r['name']:r for r in read(OUT/'first.csv') if float(r['face'])==28}
    cols = [r for r in read(OUT/'profiles.csv') if r['region']=='interior']

    def profile(name):
        return np.array([100*float(r['fraction']) for r in cols if r['name']==name])

    fig = plt.figure(figsize=(13,6.6))

    def note(x,y,text,size=10,**kw):
        fig.text(x,y,text,color=INK,fontsize=size,**kw)

    note(.05,.913,'The Laramide slab mostly stays shallow under the current resistance',18,weight='bold')
    note(.05,.857,'North American interior    /    100–60°W, 25–50°N     •     Each pair compares the same plate history under two different laws at 660 km.',10)
    note(.05,.758,'Where the 75–99 Ma group went first',13,weight='bold')
    note(.564,.758,'Present density from all slab ages',13,weight='bold')
    note(.05,.713,'Share of injected mass by the present day')
    note(.564,.713,'Share of the positive anomaly below 700 km')
    a = fig.add_axes([.211,.246,.286,.397])
    b = fig.add_axes([.597,.246,.36,.397])
    ticks = [0,1,2.5,3.5,5,6]
    labels = []
    for i,(code,label) in enumerate([('EEE','Mapped'),('whole','Added ages'),('LLL','Prescribed')]):
        for j,(mode,title) in enumerate([('partial','current'),('phase','thermal')]):
            r = first[f'{code}-{mode}-8-1']
            y = ticks[i*2+j]
            labels.append(label+'   /   '+title)
            left = 0.
            for key,color in [('down',TEAL),('side',RUST),('left',SAND)]:
                size = 100*float(r[key])
                a.barh(y,size,height=.75,left=left,color=color)
                if size>12:
                    a.text(left+size/2,y,f'{size:.1f}%',color=INK if key=='left' else 'white',
                           fontsize=9,ha='center',va='center',weight='bold')
                left += size
    a.set_xlim(0,100)
    a.set_ylim(6.6,-.6)
    a.set_yticks(ticks,labels,fontsize=9)
    a.set_xticks([0,25,50,75,100],['0%','25%','50%','75%','100%'])
    for x,color,txt in [(.05,TEAL,'Crossed 1,700 km'),(.216,RUST,'Exited sideways'),(.36,SAND,'Still above')]:
        fig.text(x,.153,'■',color=color,fontsize=13)
        note(x+.018,.155,txt,9)
    for i,(name,label,color) in enumerate([('EEE-partial','Mapped, current',BLUE),
                                         ('EEE-phase','Mapped, thermal',TEAL),
                                         ('LLL-phase','Prescribed, thermal',RUST)]):
        b.bar(np.arange(4)+(i-1)*.22,profile(name+'-8-1'),.194,color=color,label=label)
    for i,(x,y) in enumerate(zip(profile('smean2'),profile('s40rts'))):
        b.fill_between([i-.4,i+.4],x,y,color=INK,alpha=.25)
        b.hlines([x,y],i-.4,i+.4,color=INK,lw=1.4)
    b.legend(loc='upper right',fontsize=8.4,frameon=True,facecolor='white',
             edgecolor='none',framealpha=1.,labelcolor=INK)
    b.set_ylim(0,72)
    b.set_yticks([0,15,30,45,60],['0%','15%','30%','45%','60%'])
    b.set_xticks(range(4),['700–1,000','1,000–1,700','1,700–2,500','2,500–2,891'],fontsize=8.6)
    note(.603,.155,'Depth in km     /     Dark marks show Smean2 and S40RTS',9)
    for ax in (a,b):
        ax.spines[:].set_visible(False)
        ax.set_axisbelow(True)
        ax.grid(axis='x' if ax is a else 'y',color='#dfe6e9')
        ax.tick_params(length=0,pad=6,colors=INK)
    note(.05,.058,'The prescribed background retains the mapped group. Added ages are estimates. Flow uses degrees 1–8. Less than 0.1% escaped through the top.',9)
    fig.savefig(OUT/'transit.png',dpi=125)


if __name__=='__main__':
    main()
