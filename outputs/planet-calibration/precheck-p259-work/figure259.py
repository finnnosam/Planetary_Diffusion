"""Work by age, matched velocities, and the measured transition comparison."""
import numpy as np
from states259 import OUT,read
from figure245 import INK,RUST,BLUE,plt

GREEN = '#236d55'


def main():
    series = read(OUT/'dated.csv')
    sites = read(OUT/'phase.csv')
    fig,axes = plt.subplots(1,2,figsize=(13.6,5.9),gridspec_kw={'width_ratios':[1.25,1]})
    fig.subplots_adjust(left=.064,bottom=.22,right=.97,top=.73,wspace=.39)
    def text(x,y,s,size=11,**kw):
        fig.text(x,y,s,color=INK,size=size,**kw)
    text(.04,.91,'Plate motion and the depth of the 660 km transition',19,weight='bold')
    text(.04,.843,'Prescribed Earth   /   The viscosity test changes only the outer 100 km. The transition test holds the density field fixed.',11)
    for ax in axes:
        ax.spines[:].set_visible(False)
        ax.tick_params(colors=INK,length=0,pad=6)
    ax,b = axes
    ax.set_title('Power supplied by plate motion (TW)',loc='left',size=13,weight='bold',color=INK,pad=12)
    ax.set_xlim(100,0)
    ax.set_ylim(0,21)
    ax.set_xticks(np.arange(0,101,20))
    ax.grid(axis='y',color='#dfE5ec')
    ax.set_xlabel('Millions of years before present',color=INK,labelpad=9)
    for profile,field,c,label in [('sh08','lid',RUST,'Original outer viscosity'),
                                  ('sh08','body',BLUE,'Buoyancy, original case'),
                                  ('continuation','lid',GREEN,'Lower outer viscosity')]:
        rows = [r for r in series if r['code']=='local' and r['key']=='full' and r['profile']==profile and int(r['age'])<=100]
        ax.plot([float(r['age']) for r in rows],[float(r[field]) for r in rows],c=c,marker='o',ms=4,lw=2,label=label)
    ax.legend(loc='upper right',frameon=False,fontsize=9)
    b.set_title('Depth variation at 412 sites (km)',loc='left',size=13,weight='bold',color=INK,pad=12)
    r, = [r for r in sites if r['code']=='local' and r['key']=='P']
    b.set(xlim=(0,13),ylim=(-.6,4.8),yticks=list(range(5)),
          yticklabels=['Pressure alone','Thermal alone','Combined','Linear slope¹','Resistance'])
    b.grid(axis='x',color='#dfe5ec',zorder=0)
    for i,key in enumerate(['pressure','thermal_adjusted','equilibrium','linear','partial']):
        v = float(r[key])
        b.barh(i,v,color=RUST if i==4 else BLUE,height=.53,zorder=3)
        b.text(v+.18,i,f'{v:.2f}',va='center',color=INK,size=10)
    b.axvline(float(r['obs']),c=GREEN,lw=1.6,ls='--')
    b.text(7.85,1.92,'Wang et al.\n7.65 km',color=GREEN,size=10)
    b.set_xlabel('Standard deviation across 10° caps',color=INK,labelpad=9)
    text(.04,.047,'Left uses partial resistance and imposed motion. Right uses the free-slip partial-resistance history at present.  ¹ Constant slope with pressure.',9.5)
    fig.savefig(OUT/'work.png',dpi=118)
    plt.close(fig)


if __name__=='__main__':
    main()
