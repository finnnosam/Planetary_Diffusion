"""Earth and model comparisons using the same two seismic fields throughout."""
from base273 import OUT, read, np
from basins273 import FOCUS
from figure245 import plt, INK, RUST

COLORS = [INK,'#6988a4',RUST,'#007d78']
LABELS = ['Smean2','S40RTS','Local supply','Trench supply']


def table(name,**kw):
    return [r for r in read(OUT/(name+'.csv')) if all(r[k]==str(v) for k,v in kw.items())]


def bars(ax,labels,values,subset=False):
    start = 2 if subset else 0
    width = .31 if subset else .19
    for i,line in enumerate(np.array(values).T):
        ax.bar(np.arange(len(labels))+width*(i-(len(values[0])-1)/2),line,.88*width,
               label=LABELS[start+i],color=COLORS[start+i])
    ax.set_xticks(range(len(labels)),labels)
    ax.axhline(0,lw=.9,color=INK)


def main():
    fig,axes = plt.subplots(2,2,figsize=(13.5,9.35))
    fig.subplots_adjust(left=.09,right=.96,bottom=.135,top=.803,wspace=.29,hspace=.56)
    def text(x,y,s,size=11,**kw):
        fig.text(x,y,s,size=size,color=INK,**kw)
    text(.049,.94,'Farallon  /  A trench position can point to younger material',20,weight='bold')
    text(.05,.899,'Present mantle at 1,800–2,300 km depth   ·   Degrees 2–8   ·   Both simulations use 56 latitude rings and Superbee')
    for ax,title in zip(axes.ravel(),['Where the strongest anomaly falls today',
                       'Global match to ancient trench positions','Farallon share of the global contrast',
                       'Which material produces that share?']):
        ax.set_title(title,loc='left',color=INK,pad=13,weight='bold',size=13)
        ax.set_axisbelow(True)
        ax.grid(axis='y',color='#dde6ed')
        ax.spines[:].set_visible(False)
        ax.tick_params(labelsize=10,length=0,pad=6,colors=INK)
    a,b,c,d = axes.ravel()
    x = table('boxes',part='total',band='deep')
    boxes = [{r['field']:float(r['density']) for r in x if int(r['west'])==k} for k in range(-110,-30,20)]
    bars(a,['110–90°W','90–70°W','70–50°W','50–30°W'],[[r[k] for k in FOCUS] for r in boxes])
    a.set_xlabel('Longitude at 30–50°N',color=INK,labelpad=8)
    a.set_ylabel('Density anomaly (kg/m³)',color=INK)
    names = ['M19','M22','S12','S12-aligned']
    ticks = ['Müller 2019','Müller 2022','Seton 2012','Seton aligned']
    labels = table('shares',band='deep',mode='cells')
    for ax,far in [(b,False),(c,True)]:
        vals = [[sum(float(r[k]) for r in labels if r['model']==name and
                      (not far or r['group']=='Farallon')) for k in FOCUS] for name in names]
        bars(ax,ticks,vals)
        ax.set_ylabel('Contrast (global RMS units)',color=INK)
        ax.set_ylim(-.12,.42)
        ax.set_xlabel('Reconstruction used to sample all four fields',color=INK,labelpad=8)
    tags = table('components',model='M19',group='Farallon')
    rows = [{r['field']:float(r['delta']) for r in tags if r['part']==k}
            for k in ['far170','far100','farOther','older','other','warm']]
    bars(d,['170–190','100–130','Other F.','Pre-250','Other','Warm'],[[r[k] for k in FOCUS[2:]] for r in rows],True)
    d.set_ylabel('Contribution (global RMS units)',color=INK)
    d.set_xlabel('First three bars group Farallon by burial age (Ma)',color=INK,labelpad=8)
    fig.legend(*a.get_legend_handles_labels(),ncol=4,loc='center',bbox_to_anchor=(.51,.856),frameon=False)
    text(.05,.049,'Contrast measures how much denser the mantle is under 170–190 Ma trench positions than under 100–130 Ma positions.',10)
    text(.05,.024,'The lower right panel partitions the Müller 2019 Farallon result. Pre-250 includes all older inputs. Other covers remaining cold sources.',10)
    fig.savefig(OUT/'farallon.png',dpi=115)


if __name__=='__main__':
    main()
