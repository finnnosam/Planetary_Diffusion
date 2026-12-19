"""Preview the imported series without comparing positions across different frames."""
import csv
import numpy as np
import matplotlib
matplotlib.use('Agg')
from matplotlib import pyplot as plt
from scripts.geoid_history import ROOT

INK = '#17374a'
BLUE = '#166489'
RUST = '#ae4d28'


def rows(name):
    with (ROOT/name).open(encoding='utf8') as f:
        return list(csv.DictReader(f))


def main():
    fig, axes = plt.subplots(2, 1, figsize=(12, 7.6))
    fig.subplots_adjust(left=.093, right=.95, top=.8, bottom=.125, hspace=.67)
    fig.text(.044,.926,'Historical Earth references',size=21,weight='bold',color=INK)
    fig.text(.044,.875,'The maps come from a mantle simulation. The pole paths use paleomagnetic records and plate rotations.',
             size=11,color=INK)
    ax, below = axes
    series = rows('spectrum.csv')
    for kind,label,color in [('geoid','Full model',BLUE),('geoid_nolvv','Upper 350 km homogenized',RUST)]:
        pts = [r for r in series if r['model']==kind]
        x = [float(r['age_ma']) for r in pts]
        y = [float(r['rms_l2_m']) for r in pts]
        ax.plot(x,y,lw=1.8,c=color,marker='.',label=label)
        for r,t,v in zip(pts,x,y,strict=True):
            if r['interpolated']=='True':
                ax.plot(t,v,'o',mec=color,mfc='white',ms=7,mew=1.6,label='Interpolated')
    ax.set_ylabel('RMS height (m)')
    ax.set_title('Degree 2 geoid amplitude   /   Frasson et al. (2024)',loc='left',weight='bold',pad=26)
    below.set_title('True polar wander   /   Vaes & van Hinsbergen (2025)',loc='left',weight='bold',pad=26)
    below.set_ylabel('Distance from north pole (°)')
    for frame,c in zip(['M22','T08','D12','M93'],[BLUE,RUST,'#358061','#825699'],strict=True):
        pts = [r for r in rows('tpw_10myr.csv') if r['series']==frame and float(r['age_ma'])<=250]
        below.plot([float(r['age_ma']) for r in pts],[90-float(r['north_lat_deg']) for r in pts],
                   lw=1.8,marker='.',color=c,label=frame)
    for a in axes:
        a.set_xlim(250,0)
        a.set_ylim(bottom=0)
        a.set_xticks(np.arange(0,251,25))
        a.spines[:].set_visible(False)
        a.tick_params(colors=INK,length=0,pad=6)
        a.grid(axis='y',lw=.7,color='#dee6eb')
        a.legend(ncol=4,loc='lower left',bbox_to_anchor=(0,.99),frameon=False,
                 borderaxespad=0,fontsize=9)
        a.title.set_color(INK)
        a.yaxis.label.set_color(INK)
    below.set_xlabel('Millions of years before present',color=INK,labelpad=9)
    fig.text(.09,.022,'Pole paths share a paleomagnetic input. Only the M22 reference frame extends beyond 120 Ma here.',
             size=10,color=INK)
    fig.savefig(ROOT/'preview.png',dpi=120)
    plt.close(fig)


if __name__ == '__main__':
    main()
