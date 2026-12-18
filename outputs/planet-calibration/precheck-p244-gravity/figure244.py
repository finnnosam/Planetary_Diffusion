"""Paired gravity and relief readings, with the depth attribution in score units."""
import csv
from pathlib import Path
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
import numpy as np

OUT = Path(__file__).resolve().parents[2]/'earth-gravity-244'
INK,PALE,OPEN,PARTIAL,BAD = '#173246','#dde5e9','#416b94','#007972','#bd5225'


def rows(file):
    with (OUT/(file+'.csv')).open() as f:
        return list(csv.DictReader(f))


def main():
    results = {(r['run'],r['interface']):r for r in rows('responses')}
    runs = {'control':'Original','geometry':'Geometry','continuity':'Continuity','junction':'Junction',
            'local':'Local contacts','profile':'Variable sinking','E3 thermodynamic':'Reconstructed flux'}
    names = [s for s in runs if (s,'partial') in results]
    fig = plt.figure(figsize=(12,7.4),facecolor='white')
    def label(x,y,s,size=10,**kw):
        return fig.text(x,y,s,color=INK,fontsize=size,**kw)
    label(.045,.925,'Why the gravity fit changed on prescribed Earth',21,weight='bold')
    label(.045,.877,'250 million years of plate motion     /     Present-day response to the same buried slabs under two flow assumptions',11)
    for k,left,title,key,lo,hi,good in [
            (0,.192,'Gravity fit','chambat_VR',-1.18,.77,(.5,.77)),
            (1,.608,'Slab-driven relief  (m)','rms',0,735,(150,300))]:
        ax = fig.add_axes([left,.461,.337,.305])
        label(left,.797,title,13,weight='bold')
        ax.set_xlim(lo,hi)
        ax.set_ylim(len(names)-.45,-.55)
        ax.axvspan(*good,color='#e0f2e6')
        for i,s in enumerate(names):
            a,b = [float(results[s,m][key]) for m in ('open','partial')]
            ax.plot([a,b],[i,i],color='#b7c7d0',lw=1.7)
            ax.scatter(a,i,color=OPEN,marker='o',s=43,zorder=4)
            ax.scatter(b,i,color=PARTIAL,marker='D',s=44,zorder=4)
            for val,col,side in [(a,OPEN,1),(b,PARTIAL,-1)]:
                text = f'{val:.2f}' if not k else f'{val:.0f}'
                ax.annotate(text,(val,i),xytext=(side*9,0),textcoords='offset points',
                            va='center',ha='left' if side>0 else 'right',fontsize=9,color=col)
        ax.set_yticks(range(len(names)),[runs[s] for s in names] if not k else ['']*len(names))
        ax.tick_params(length=0,labelcolor=INK,pad=7,labelsize=10)
        ax.spines[:].set_visible(False)
        ax.grid(axis='x',color=PALE,lw=.75)
        ax.set_axisbelow(True)
        if not k:
            ax.axvline(0,color=INK,lw=.85)
            ax.set_xticks([-1,-.5,0,.5])
    label(.19,.376,'●  Open flow',11,weight='bold').set_color(OPEN)
    label(.36,.376,'◆  Partial flow at 660 km',11,weight='bold').set_color(PARTIAL)
    label(.625,.376,'Shading marks the target range',10)
    label(.045,.29,'Where the score changed',13,weight='bold')
    label(.045,.247,'Original to continuity, partial flow',10)
    label(.045,.193,'Gravity fit uses EGM2008 variance reduction',9)
    label(.045,.167,'at degrees 2–8 with the Chambat correction.',9)
    label(.045,.124,'Higher is better. Zero means a prediction of',9)
    label(.045,.098,'no anomalies would have the same error.',9)
    label(.045,.055,'Relief is air-loaded RMS at degrees 1–31.',9)
    ax = fig.add_axes([.529,.078,.401,.227])
    depth = {'upper':'300–660 km','shallow lower':'660–1,000 km','middle':'1,000–1,700 km','deep':'1,700–2,850 km'}
    data = rows('degrees')
    for i,band in enumerate(depth):
        d = sum(float(r['delta']) for r in data if r['a']=='control' and r['b']=='continuity'
                and r['depth']==band and r['obs']=='chambat')
        ax.barh(i,d,color=BAD if d<0 else PARTIAL,height=.53)
        ax.text(d+(.008 if d>=0 else -.008),i,f'{d:+.3f}',ha='right' if d<0 else 'left',va='center',color=INK)
    ax.axvline(0,color=INK,lw=1)
    ax.set_yticks(range(4),depth.values())
    ax.set_ylim(3.5,-.5)
    ax.set_xlim(-.37,.083)
    ax.set_xticks([])
    ax.tick_params(length=0,labelcolor=INK,pad=5)
    ax.spines[:].set_visible(False)
    fig.savefig(OUT/'gravity.png',dpi=145)
    plt.close(fig)


if __name__=='__main__':
    main()
