"""Endpoint sensitivity versus the age of the turnaround on the finer grid."""
import numpy as np
from run255 import OUT, folder, KEYS, CODES
from cross254 import history
from figure245 import plt, INK, BLUE, RUST


def main():
    fig = plt.figure(figsize=(13,7.6))
    def text(x,y,s,size=10,**kw):
        fig.text(x,y,s,fontsize=size,color=kw.pop('color',INK),**kw)
    text(.055,.918,'Flow resolution changes when old Izanagi turns upward',21,weight='bold')
    text(.055,.865,'Mean depth of material buried at 224–200 Ma under plate 380. Both runs use partial resistance from 125 Ma onward.',11)
    text(.055,.805,'Boundary before 125 Ma',10,weight='bold')
    text(.234,.805,'Partial resistance',11,color=BLUE,weight='bold')
    text(.397,.805,'Thermal equilibrium with pressure',11,color=RUST,weight='bold')
    text(.71,.805,'Dashed   degree 16       Solid   degree 24',10)
    for i,(code,title) in enumerate(zip(CODES,('Prescribed Earth','Mapped reconstruction'))):
        left = .09+.475*i
        text(left,.733,title,13,weight='bold')
        ax = fig.add_axes([left,.32,.388,.376])
        ax.set_xlim(125,0)
        ax.set_ylim(2460,1250)
        ax.set_xticks([125,100,75,50,25,0])
        ax.set_yticks([1400,1600,1800,2000,2200,2400])
        if not i:
            ax.set_ylabel('Mean depth (km)',color=INK,labelpad=9)
        ax.set_xlabel('Million years ago',color=INK,labelpad=6)
        ax.spines[:].set_visible(False)
        ax.tick_params(length=0,pad=6,colors=INK)
        ax.grid(axis='y',color='#dae2e6',lw=.8)
        ax.axvspan(0,75,color='#f0f4f7')
        ax.axvline(75,lw=.9,color='#96a8b4')
        text(left,.198,'Net depth change over the shaded 75 Myr',10,weight='bold')
        t = np.arange(125,-1,-1)
        for j,(mode,color) in enumerate(zip(KEYS,(BLUE,RUST))):
            y = .151-.041*j
            text(left,y,('Partial','Thermal')[j],10,color=color,weight='bold')
            for k,l in enumerate((16,24)):
                h = history(folder(code,mode,64,1,l))
                d = np.array([h[a]['depth'] for a in t])
                ax.plot(t,d,'-' if k else '--',lw=2.4 if k else 1.8,color=color)
                peak = d.argmax()
                ax.scatter(t[peak],d[peak],s=40,color=color if k else 'white',edgecolor=color,zorder=4)
                delta = d[-1]-h[75]['depth']
                name = 'rise' if delta<0 else 'sink'
                text(left+.084+.163*k,y,f'Degree {l}   {name} {abs(delta):.0f} km',10)
    text(.055,.035,'Circles mark maximum depth. The transport grid has 64 latitude rows and 52 radial layers. These are simulated paths.',10)
    fig.savefig(OUT/'resolution.png',dpi=135)
    plt.close(fig)


if __name__=='__main__':
    main()
