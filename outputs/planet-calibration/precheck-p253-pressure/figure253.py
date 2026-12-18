"""The same burial events in two runs, at the same ages and grid resolution."""
import numpy as np
from pressure253 import OUT
from evidence253 import field
from figure245 import plt, INK, BLUE, RUST


def main():
    fig = plt.figure(figsize=(13,6.5))

    def note(x,y,s,size=10,**kw):
        fig.text(x,y,s,color=INK,fontsize=size,**kw)

    note(.047,.918,'The older Izanagi slab sinks sooner, then rises and moves south',19,weight='bold')
    note(.047,.856,'Material entering beneath plate 380 at 224–200 Ma    /    Solid lines use prescribed Earth. Dashes use the mapped reconstruction.',11)
    axes = [fig.add_axes([x,.29,.245,.43]) for x in [.088,.411,.735]]
    for ax,x,title in zip(axes,[.05,.375,.7],['Mean depth (km)','Latitude of centre','Deep seismic alignment']):
        note(x,.763,title,12.5,weight='bold')
        ax.set_axisbelow(True)
        ax.spines[:].set_visible(False)
        ax.grid(axis='y',color='#dae3e6')
        ax.tick_params(length=0,pad=6,colors=INK,labelsize=9)
        ax.set_xlim(175,0)
        ax.set_xticks([175,150,125,100,75,50,25,0])
        ax.set_xlabel('Millions of years ago',color=INK,labelpad=9)
    axes[0].set_ylim(2600,500)
    axes[0].set_yticks([660,1000,1500,2000,2500],['660','1,000','1,500','2,000','2,500'])
    axes[0].axhspan(1700,2500,color=INK,alpha=.046)
    axes[1].set_ylim(40,75)
    axes[1].set_yticks([40,50,60,70],['40°N','50°N','60°N','70°N'])
    axes[2].set_ylim(-.03,.17)
    axes[2].set_yticks([0,.05,.1,.15],['0','0.05','0.10','0.15'])
    axes[2].axhline(0,color=INK,lw=.8)
    for code,ls in [('local','-'),('EEE','--')]:
        for mode,color in [('partial',BLUE),('pressure',RUST)]:
            table = field(code,mode,8,'single')
            t = np.arange(175,-1,-1)
            for ax,key in zip(axes,['depth','lat','smean2']):
                y = [table[age][key] for age in t]
                ax.plot(t,y,color=color,lw=2.15,ls=ls)
                ax.scatter(0,y[-1],s=20,color=color,zorder=5,clip_on=False)
    for x,text,color in [(.052,'Partial resistance',BLUE),(.245,'Thermal phase change with pressure',RUST)]:
        fig.text(x,.132,'━━',color=color,fontsize=13)
        note(x+.034,.134,text,10.5,weight='bold')
    note(.61,.134,'Shading marks the 1,700–2,500 km band.',10)
    note(.05,.064,'Right panel shows the group’s contribution to the present Smean2 degree-four pattern at each time. Past values track movement relative to today’s pattern.',9.5)
    fig.savefig(OUT/'return.png',dpi=125)


if __name__=='__main__':
    main()
