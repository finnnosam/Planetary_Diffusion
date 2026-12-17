"""Pass 242 comparison of matched contacts, full history and independent scoring."""
import csv
import sys

import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
import numpy as np
from matplotlib.lines import Line2D

from control242 import OUT, PREV

INK, GREY, OLD, NEW, REF, GOLD = '#173247','#526d7f','#b45232','#00766f','#233d59','#997026'
BG, GRID = '#f9faf8','#dce5e6'


def rows(name,folder=OUT,**filters):
    with (folder/f'{name}.csv').open() as f:
        return [r for r in csv.DictReader(f) if all(r[k]==v for k,v in filters.items())]


def style(ax,title,subtitle):
    ax.set_title(title,loc='left',fontsize=15,pad=32,weight='bold')
    ax.text(0,1.04,subtitle,transform=ax.transAxes,color=GREY,size=10)
    ax.grid(True,axis='x',color=GRID,lw=.85)
    ax.tick_params(length=0,pad=7,labelsize=10,colors=GREY)
    ax.set_axisbelow(True)
    for spine in ax.spines.values():
        spine.set_visible(False)


def sites(ax,t,arm):
    expected = 301 if t==63 else 659
    place = 'Koryak–Kamchatka' if t==63 else 'Izu–Bonin–Mariana'
    data = rows('contacts',run=arm,t=str(t))
    style(ax,f'{t} Ma    {place}','Each dot is one original overlap, sorted by latitude')
    for j,r in enumerate(sorted(data,key=lambda r:-float(r['lat']))):
        d = float(r['km'])
        marker = 'o' if float(r['speed'])>0 else 's'
        color = GOLD if d>150 else NEW if int(r['material'])==expected else OLD
        ax.hlines(j,0,d,color=GRID,lw=1.5)
        ax.scatter(d,j,marker=marker,s=40,color=color,zorder=4)
    ax.axvline(150,color=GREY,lw=1,ls='--')
    ax.set(ylim=(len(data)-.45,-.55),yticks=[],xlim=(-7,378 if t==29 else 241))
    ax.set_xlabel('Distance to reconstructed trench  ·  km',color=GREY,fontsize=10)
    ax.text(.98,.94,'Eurasia above' if t==63 else 'East Shikoku above',ha='right',va='top',
            color=NEW,transform=ax.transAxes,weight='bold',size=10)
    ax.text(.98,.84,f"{sum(int(r['material'])==expected for r in data)} of {len(data)} sites",
            ha='right',va='top',color=INK,transform=ax.transAxes,size=11)
    ax.text(.98,.73,'Original run  0',ha='right',va='top',color=OLD,transform=ax.transAxes,size=10)


def ages(ax,arm):
    style(ax,'231–228 Ma    Izanagi','Age at the three openings and the later sample')
    data = [r for r in rows('contacts',run=arm) if int(r['t'])>=228]
    original = {r['node']:r for r in rows('contacts',run='control')}
    labels = []
    for i,r in enumerate(data):
        labels.append(f"{r['t']} Ma   {float(r['lon']):.1f}° E")
        x = [float(original[r['node']]['model_age']),float(r['local_age']),float(r['model_age'])]
        ax.hlines(i,min(x),max(x),color=GRID,lw=3)
        for a,color,marker in zip(x,(OLD,REF,NEW),('o','D','o')):
            ax.scatter(a,i,color=color,marker=marker,s=46,zorder=3)
            ax.text(a,i-.19,f'{a:.1f}',ha='center',color=color,size=10)
    ax.set(yticks=range(4),yticklabels=labels,xlim=(-7,119),ylim=(3.5,-.56))
    ax.set_xlabel('Age of ocean floor  ·  Myr',color=GREY,fontsize=10)


def flux(ax,arm):
    style(ax,'32–8 Ma    Entry area','Ocean floor entering trenches  ·  million km²')
    names = ['global','Andes','East Asia']
    for j,region in enumerate(names):
        ref = float(rows('earth-entry',PREV,region=region,hi='32',lower='-1',upper='-1')[0]['area'])/1.e6
        for k,(run,color) in enumerate([('control',OLD),(arm,NEW),('Earth',REF)]):
            val = ref if k==2 else float(rows('flux',region=region,run=run)[0]['area'])/1.e6
            y = j+(k-1)*.24
            ax.barh(y,val,height=.17,color=color)
            ax.text(val+1.2,y,f'{val:.2f}',va='center',size=10,color=color)
    ax.set(yticks=range(3),yticklabels=['Global','Andes','East Asia'],xlim=(0,90),ylim=(2.5,-.5))


def direction(ax,arm):
    style(ax,'32–8 Ma    Opposing mass','Share moving against the nearest reconstructed trench')
    for j,region in enumerate(['global','Andes','East Asia']):
        for k,(run,color) in enumerate([('control',OLD),(arm,NEW)]):
            val = float(rows('flux',region=region,run=run)[0]['pct'])
            y = j+(k-.5)*.28
            ax.barh(y,val,height=.21,color=color)
            ax.text(val+.7,y,f'{val:.1f}%',va='center',size=10,color=color)
    ax.set(yticks=range(3),yticklabels=['Global','Andes','East Asia'],xlim=(0,51),ylim=(2.5,-.5))


def levels(ax,arm):
    style(ax,'40 Ma to present    Lowlands','Height change relative to sea  ·  metres')
    labels = []
    ax.axvline(0,color=INK,lw=.8)
    for i,r in enumerate(rows('lowlands',run=arm,mode='raw')):
        labels.append(r['region'].replace('Parana','Paraná'))
        old = rows('lowlands',run='control',region=r['region'],mode='raw')[0]
        vals = [float(old['relative']),float(r['relative']),float(r['earth'])]
        for k,(val,color,marker) in enumerate(zip(vals,(OLD,NEW,REF),('o','o','D'))):
            ax.scatter(val,i+(k-1)*.18,color=color,marker=marker,s=43,zorder=3)
    ax.set(yticks=range(5),yticklabels=labels,xlim=(-145,180),ylim=(4.5,-.5))


def draw(arm):
    full = arm in ('history','continuous')
    plt.rcParams.update({'text.color':INK,'axes.titlecolor':INK,'font.family':'DejaVu Sans',
                         'figure.facecolor':BG,'axes.facecolor':BG})
    fig = plt.figure(figsize=(16.7,10.4))
    axes = [fig.add_axes([x,y,.247,.268]) for y in (.526,.134) for x in (.068,.399,.72)]
    fig.text(.044,.937,'Prescribed Earth   /   Moving trenches and ocean age',size=24,weight='bold')
    title = 'Full 250 Myr history' if full else 'Paired replays from 66, 42 and 240 Ma'
    fig.text(.045,.899,title+'   ·   n217   ·   Fixed water inventory and solved sea level',size=12,color=GREY)
    rule = 'Continuity' if arm=='continuous' else 'Geometry'
    symbols = [(OLD,'o','Original'),(NEW,'o',rule),(REF,'D','Earth reconstruction'),(GOLD,'s','Beyond 150 km')]
    fig.legend(handles=[Line2D([],[],marker=m,color=c,lw=0,markersize=8,label=label) for c,m,label in symbols],
               loc='upper right',bbox_to_anchor=(.984,.938),frameon=False,ncol=2,fontsize=11)
    sites(axes[0],63,arm if full else 'north3')
    sites(axes[1],29,arm)
    ages(axes[2],arm if full else 'carry')
    flux(axes[3],arm)
    direction(axes[4],arm)
    levels(axes[5],arm)
    fig.text(.045,.054,'Trench sites   •   Circles show positive reconstructed closure. Squares show zero or negative closure. The dashed line marks the 150 km comparison radius.',size=10.5,color=GREY)
    fig.text(.045,.028,'Müller et al. (2019)   /   Reconstructed trench directions and seafloor age grids   •   PALEOMAP, Scotese & Wright (2018), CC BY 4.0   /   Fixed lowland samples',size=10.5,color=GREY)
    fig.savefig(OUT/(arm+'.png' if full else 'paired.png'),dpi=125)
    plt.close(fig)


if __name__=='__main__':
    draw(sys.argv[1] if len(sys.argv)>1 else 'combined')
