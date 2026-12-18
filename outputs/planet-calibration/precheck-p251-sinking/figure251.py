"""Show common material trajectories and distinguish them from total positive seismic columns."""
import numpy as np
from run251 import OUT, directory, read
from figure245 import plt, INK, BLUE, RUST

TEAL = '#087466'
GREY = '#75627d'


def main():
    fig = plt.figure(figsize=(12.8,6.65))
    def label(x,y,text,size=10,**kwargs):
        fig.text(x,y,text,fontsize=size,color=INK,**kwargs)
    label(.05,.92,'Missing ages change how far the Laramide slab sinks',20,weight='bold')
    label(.05,.862,'Every run tracks the same group. Earlier seafloor maps supply estimated ages for gaps in the reconstructed trench record.',10.5)
    a = fig.add_axes([.099,.261,.365,.448])
    b = fig.add_axes([.579,.261,.35,.448])
    groups = [('EEE',BLUE,'Reconstruction'),('Eearlier',TEAL,'Older Farallon ages added'),
              ('outside',RUST,'Ages added beyond the corridor'),('LLL',GREY,'Prescribed background')]
    for i,(code,color,title) in enumerate(groups):
        steps = read(directory(code,'both',8)/'steps.csv')
        t = np.array([float(x['t']) for x in steps])
        depth = np.array([float(x['depth']) for x in steps])
        a.plot(t,depth,color=color,lw=2.5,label=title)
        a.scatter(0,depth[-1],s=26,color=color,clip_on=False,zorder=5)
        a.text(-2,depth[-1],f'{depth[-1]:,.0f}',ha='left',va='center',color=color,weight='bold',fontsize=9)
    a.set_xlim(92,0)
    a.set_ylim(1460,640)
    a.set_yticks([660,800,1000,1200,1400])
    a.set_xticks([90,75,60,45,30,15,0])
    a.set_title('Mean depth of tracked material (km)',loc='left',weight='bold',color=INK,pad=13)
    a.set_xlabel('Millions of years ago',color=INK,labelpad=7)
    a.legend(loc='lower left',fontsize=9,frameon=False,labelcolor=INK)
    a.axvline(65,ymin=.37,ls=':',lw=1,color='#92a0a6')
    a.text(64,965,'65 Ma',color=INK,fontsize=9)
    b.set_title('North American interior today',loc='left',weight='bold',color=INK,pad=13)
    profiles = read(OUT/'profiles.csv')
    def fractions(name):
        return [100*float(v['fraction']) for v in profiles if v['region']=='interior' and v['name']==name]
    for i,(code,color,title) in enumerate(groups):
        b.bar(np.arange(4)+(i-1.5)*.185,fractions(code+'-both-8'),.162,color=color)
    for i,(x,y) in enumerate(zip(fractions('smean2'),fractions('s40rts'))):
        b.fill_between([i-.43,i+.43],x,y,color=INK,alpha=.28)
        b.plot([i-.43,i+.43],[x,x],lw=1.6,color=INK)
        b.plot([i-.43,i+.43],[y,y],lw=1.6,color=INK)
    b.set_ylim(0,65)
    b.set_yticks([0,15,30,45,60],['0%','15%','30%','45%','60%'])
    b.set_xticks(range(4),['700–1,000','1,000–1,700','1,700–2,500','2,500–2,891'],fontsize=8.5)
    b.set_xlabel('Depth interval (km)',color=INK,labelpad=7)
    b.text(3.45,61,'Dark lines show Smean2 and S40RTS',color=INK,ha='right',fontsize=9)
    for ax in (a,b):
        ax.spines[:].set_visible(False)
        ax.set_axisbelow(True)
        ax.grid(axis='y',color='#dfe6e9')
        ax.tick_params(length=0,pad=6,colors=INK)
    label(.05,.107,'Left   /   The prescribed and reconstructed backgrounds give depths over 50 km apart from 65 Ma onward for the 75–99 Ma Laramide group.',9.5)
    label(.05,.063,'Right   /   Share of the entire positive density anomaly below 700 km, including all ages and sources. All runs use flow through degree eight.',9.5)
    fig.savefig(OUT/'sinking.png',dpi=125)


if __name__=='__main__':
    main()
