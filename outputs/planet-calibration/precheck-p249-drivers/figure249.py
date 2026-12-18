"""Show the recovered trench and the remaining common drift."""
import numpy as np
from run249 import data, read, OUT, select, PAIRS
from match244 import E3
from figure245 import plt, INK, RUST, BLUE


def main():
    fig = plt.figure(figsize=(12,6.3))
    def label(x,y,s,size=10,**kw):
        fig.text(x,y,s,fontsize=size,color=INK,**kw)
    label(.055,.925,'Restoring the Laramide trench leaves the deep drift intact',18,weight='bold')
    label(.055,.868,'Farallon beneath North America    /    Reconstructed positions at 80 Ma and modelled movement to the present',11)
    ax = fig.add_axes([.092,.22,.31,.55])
    def draw(p,c,name,size,**kw):
        lon = np.degrees(np.arctan2(p[:,1],p[:,0]))
        lat = np.degrees(np.arcsin(p[:,2]))
        ax.scatter(lon,lat,color=c,label=name,s=size,**kw)
    d = data('local')
    draw(d['pos'][select(d,PAIRS[0])&(d['burial']==80)],'#a4b2b9','Prescribed',50,marker='s')
    for path,c,title in [(E3/'trenches.npz',BLUE,'Archived'),(OUT/'supplement.npz',RUST,'Recovered')]:
        with np.load(path) as a:
            i = (a['t']==80)&(a['sub_pid']==902)&(a['over_pid']==101)&(a['conv_mm_yr']>0)
            draw(a['xyz'][i],c,title,19,edgecolors='white',linewidths=.35)
    ax.set(xlim=(-98,-84),ylim=(30,51))
    ax.set_xticks([-96,-92,-88,-84],['96°W','92°W','88°W','84°W'])
    ax.set_yticks([30,35,40,45,50],[f'{n}°N' for n in range(30,51,5)])
    ax.set_title('Trench positions at 80 Ma',color=INK,weight='bold',loc='left',pad=12)
    length = sum(float(a['length']) for a in read(OUT/'added.csv') if float(a['t'])==80)
    ax.text(-96.9,38.7,f'{length:,.0f} km\nrecovered',color=RUST,fontsize=10,weight='bold')
    ax.legend(loc='upper center',bbox_to_anchor=(.5,-.105),ncol=3,frameon=False,fontsize=9,
              columnspacing=.8,handletextpad=.25,labelcolor=INK)
    bx = fig.add_axes([.57,.22,.38,.55])
    m = {(a['source'],a['mode']): float(a['km']) for a in read(OUT/'motion.csv')
         if a['n']=='48' and a['degree']=='8' and a['refine']=='1' and a['pair']=='Farallon'}
    for i,(src,c,name) in enumerate([('local',INK,'Prescribed'),('earth',BLUE,'Archived E3'),
                                    ('repaired',RUST,'Repaired E3')]):
        for j,mode in enumerate(['partial','open','jump1000']):
            x = m[src,mode]
            y = 3.35-1.5*j-.34*i
            bx.barh(y,x,height=.26,color=c)
            bx.text(x+25,y,f'{x:,.0f}',va='center',color=c,fontsize=9,weight='bold')
            bx.text(-35,y,name,ha='right',va='center',color=c,fontsize=9)
    bx.set(xlim=(0,1500),ylim=(-.63,3.95),yticks=[],xticks=[0,500,1000,1500])
    for j,title in enumerate(['Partial resistance at 660 km','Open at 660 km','Viscosity increase at 1,000 km']):
        bx.text(0,3.64-1.5*j,title,color=INK,fontsize=10,weight='bold')
    bx.set_title('Projected eastward movement (km)',color=INK,weight='bold',loc='left',pad=12)
    for a in [ax,bx]:
        a.spines[:].set_visible(False)
        a.tick_params(length=0,pad=5,colors=INK,labelsize=9)
        a.set_axisbelow(True)
        a.grid(color='#e1e8ea',axis='both' if a==ax else 'x')
    label(.055,.05,'Movement tracks matched 100–124 Ma material now at 1,700–2,500 km depth. All three histories use the same mantle solver.',10)
    fig.savefig(OUT/'drift.png',dpi=125)


if __name__=='__main__':
    main()
