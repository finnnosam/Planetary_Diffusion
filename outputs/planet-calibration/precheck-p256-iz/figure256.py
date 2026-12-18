"""Two separate tests of the Izanagi hypothesis."""
import numpy as np
from run256 import OUT,CODES,read
from figure245 import INK,BLUE,RUST,plt

def main():
    data = read(OUT/'cohorts.csv')
    regions = read(OUT/'regions.csv')
    fig = plt.figure(figsize=(13,6.6))
    def label(x,y,text,size=10,**kw):
        fig.text(x,y,text,color=kw.pop('color',INK),fontsize=size,**kw)
    label(.045,.914,'What drives the rapid descent, and how much does it affect gravity?',19,weight='bold')
    label(.045,.852,'Two Earth histories with the same 250 Myr start and mantle physics. The tests change one part of the calculation at a time.',11)
    label(.045,.746,'1    Which Izanagi material drives flow?',13,weight='bold')
    label(.045,.69,'Fraction of the younger group now below 2,100 km',10)
    label(.54,.746,'2    Where does density affect the gravity fit?',13,weight='bold')
    label(.54,.69,'Gravity variance reduction after replacing density',10)
    for i,name in enumerate(('Prescribed Earth','Mapped reconstruction')):
        label(.045+.175*i,.597,name,10,weight='bold',color=(BLUE,RUST)[i])
    ax = fig.add_axes([.196,.21,.256,.34])
    bx = fig.add_axes([.695,.21,.263,.34])
    for a,maximum in ((ax,.55),(bx,.55)):
        a.set_xlim(0,maximum)
        a.set_ylim(3.5,-.5)
        a.spines[:].set_visible(False)
        a.set_xticks(np.arange(6)/10)
        a.tick_params(length=0,pad=7,colors=INK)
        a.grid(axis='x',color='#dde4e7')
        a.set_axisbelow(True)
    ax.set_yticks(range(4),['Neither group','Only 0–74 Ma','Only 75–99 Ma','Both groups'])
    ax.set_xticklabels([f'{i*10}%' for i in range(6)])
    for j,key in enumerate(('00','01','10','11')):
        for i,c in enumerate(CODES):
            v, = [float(r['z2100']) for r in data if r['code']==c and r['mode']==key+'-sh08' and r['age']=='recent']
            y = j+(i-.5)*.39
            ax.barh(y,v,height=.32,color=(BLUE,RUST)[i])
            ax.text(v+.009,y,f'{100*v:.1f}%',fontsize=9,va='center',color=INK)
    bx.set_yticks(range(4),['Unchanged','N. Pacific deep','N. Pacific all depths','Worldwide deep'])
    bx.axvline(.5,color=INK,linestyle='--',lw=1.1)
    for i,(region,z) in enumerate([('world','0'),('pacific','1700'),('pacific','0'),('world','1700')]):
        v = [float(r['start' if i==0 else 'alone']) for r in regions if r['region']==region and r['depth']==z]
        lo,hi = min(v),max(v)
        bx.plot([lo,hi],[i,i],lw=6,color=BLUE,solid_capstyle='round')
        bx.text(hi+.013 if i<3 else lo-.013,i,f'{lo:.3f}–{hi:.3f}',ha='left' if i<3 else 'right',
                fontsize=10,color=INK,va='center')
    label(.54,.597,'Range across two histories, two seismic models and two corrections',9)
    label(.045,.074,'Younger material was buried 0–74 Ma. Every run retains its mass.',9.5)
    label(.54,.074,'Deep means 1,700–2,500 km. The dashed line marks the 0.50 target.',9.5)
    fig.savefig(OUT/'evidence.png',dpi=125)
    plt.close(fig)


if __name__=='__main__':
    main()
