"""Generate the local comparison from measured histories and the raw trench archive."""
import csv
import numpy as np
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
from trace241 import OUT
from compare234 import E3, coords

INK,BLUE,RED,GRAY = '#172e40','#00796f','#bb4628','#687983'


def read(name,**filters):
    with (OUT/f'{name}.csv').open() as f:
        return [r for r in csv.DictReader(f) if all(r[k]==v for k,v in filters.items())]


def panel(ax,t,bounds,title):
    with np.load(E3/'trenches.npz') as f:
        i = f['t']==t
        x,y = coords(f['xyz'][i])
        closing = f['conv_mm_yr'][i]>0
    for k,color in [(closing,BLUE),(~closing,GRAY)]:
        ax.scatter(x[k],y[k],s=12,c=color,edgecolors='none')
    rows = read('earth-contacts',arm='full',t=str(t))
    ax.scatter(*[[float(r[k]) for r in rows] for k in ('lon','lat')],facecolors='none',
               edgecolors=RED,linewidths=1.6,s=52)
    ax.axis(bounds)
    ax.set_xlabel('Longitude (°E)')
    ax.set_ylabel('Latitude (°N)')
    ax.set_title(title,loc='left',fontweight='bold')


def main():
    plt.rcParams.update({'font.size':11,'text.color':INK,'axes.labelcolor':GRAY,'axes.titlecolor':INK,
                         'xtick.color':GRAY,'ytick.color':GRAY,'axes.spines.top':False,
                         'axes.spines.right':False,'axes.edgecolor':'#c2cdd1','axes.titlepad':14})
    fig,axes = plt.subplots(2,2,figsize=(13.4,10.4))
    fig.subplots_adjust(top=.83,left=.105,right=.95,bottom=.105,wspace=.42,hspace=.54)
    fig.text(.03,.945,'Which plate sinks in the western Pacific?',fontsize=23,weight='bold')
    fig.text(.03,.905,'First ocean overlaps in the fresh run (rings) and reconstructed trench samples at the same date.',fontsize=13)
    fig.text(.03,.872,'●  Closing segment',color=BLUE)
    fig.text(.19,.872,'●  Zero or negative closing speed',color=GRAY)
    fig.text(.46,.872,'○  Simulated overlap',color=RED)
    panel(axes[0,0],63,(149,164,61,67),'63 Ma   /   Pacific and Eurasia')
    panel(axes[0,1],29,(132,155,9,34),'29 Ma   /   Pacific and East Shikoku')
    a,b = axes[1]
    a.set_title('East Asian trench entry, 32–8 Ma',loc='left',weight='bold')
    labels = ['Fresh','Eurasia','E. Shikoku','Both','Restart','Earth']
    rows = read('effects',region='East Asia')
    earth = read('earth-entry',hi='32',region='East Asia',lower='-1')[0]
    for j,r in enumerate(rows+[earth]):
        area = float(r['area'])/1e6
        a.barh(j,area,height=.55,color=INK if j==5 else BLUE if j==3 else '#91b4bf')
        a.text(area+.1,j,f'{area:.2f}',va='center')
        if j<5:
            a.text(9.5,j,f"{float(r['pct']):.1f}%",ha='right',va='center',color=RED)
    a.text(9.5,-.8,'Opposed¹',ha='right',color=RED)
    a.set(yticks=range(6),yticklabels=labels,xlim=(0,9.6),ylim=(5.6,-1.2),xlabel='Million km²')
    b.set_title('Lowland height relative to sea, 40 Ma to now',loc='left',weight='bold')
    regs = ['Australia','Amazon','Parana','Europe','North America']
    for row,(key,label,c) in enumerate([('earth_m','PALEOMAP',INK),('model_m','Fresh',BLUE)]):
        changes = []
        for reg in regs:
            r = read('earth-lowlands',region=reg,mode='raw')
            changes.append(float(r[0][key])-float(r[-1][key]))
        b.barh(np.arange(5)+.17*(row*2-1),changes,height=.31,color=c,label=label)
    b.axvline(0,color=GRAY,lw=.7)
    b.set(yticks=range(5),yticklabels=['Australia','Amazon','Paraná','Europe','N. America'],
          xlabel='Mean change (metres)',ylim=(4.6,-.6))
    b.legend(frameon=False,loc='upper right')
    fig.text(.03,.037,'¹ Share of thermal mass opposed to the nearest reconstructed trench normal. Named trials substitute only the earlier pair decisions.',fontsize=10)
    fig.text(.03,.015,'Müller et al. (2019) trenches and Scotese & Wright (2018) PALEOMAP. Paleocoordinates in the mantle frame. Panels use separate scales.',fontsize=10,color=GRAY)
    fig.savefig(OUT/'comparison.png',dpi=130)
    plt.close(fig)


if __name__=='__main__':
    main()
