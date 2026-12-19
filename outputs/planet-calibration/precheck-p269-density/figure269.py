"""Depth at which the sectoral coefficient separates from seismic estimates."""
from base269 import np,read,OUT
from figure245 import plt,INK,BLUE,RUST


def plot():
    fig,(a,b) = plt.subplots(1,2,figsize=(13.6,6.2),gridspec_kw={'width_ratios':[1.1,1]})
    fig.subplots_adjust(left=.133,right=.96,top=.75,bottom=.236,wspace=.58)
    def label(x,y,s,size=10,**kw):
        fig.text(x,y,s,size=size,color=INK,**kw)
    label(.033,.91,'Where deep slab motion changes the gravity signal',19,weight='bold')
    label(.034,.85,'Prescribed Earth   /   500 Myr   /   Present day   /   Blue shows local losses and orange shows reconstructed trenches',11)
    for ax,title in [(a,'East–west density contrast'),(b,'Gravity fit against EGM2008')]:
        ax.set_title(title,loc='left',size=13,weight='bold',color=INK,pad=13)
        ax.spines[['top','left','right']].set_visible(False)
        ax.spines['bottom'].set_color('#aabebe')
        ax.tick_params(colors=INK,length=0,pad=7)
        ax.grid(axis='x',color='#e2e9ed',zorder=0)
        ax.set_axisbelow(True)
    table = read(OUT/'modes.csv')
    y = np.arange(5)
    def profile(code):
        return np.array([float(r['real']) for r in table if r['code']==code and r['m']=='2'])
    a.hlines(y,profile('s40rts'),profile('smean2'),color='#92a4ad',lw=8,label='Seismic estimates')
    a.axvline(0,color=INK,lw=.8)
    a.set_yticks(y,['300–650 km','650–1,350','1,350–1,700','1,700–2,500','2,500–2,891'])
    a.set_ylim(4.55,-.55)
    a.set_xlim(-12,4)
    a.legend(frameon=False,loc='upper left',fontsize=10)
    a.set_xlabel('Real degree 2, order 2 density coefficient (kg/m³)',labelpad=11,color=INK)
    scores = read(OUT/'scores.csv')
    limits = read(OUT/'bounds.csv')
    for code,col,dy in [('local',BLUE,-.1),('earth',RUST,.1)]:
        a.plot(profile(code),y+dy,'o-',color=col,ms=6,lw=2)
        x = [float(next(r for r in scores if r['code']==code and r['kernel']==r['path']==k)['chambat'])
             for k in ('uniform','lower','whole')]
        x.append(float(next(r for r in limits if r['code']==code and r['ref']=='chambat')['upper']))
        for i,v in enumerate(x):
            b.hlines(i+dy,0,v,color=col,lw=3)
            b.plot(v,i+dy,'o',color=col,mfc='white' if i==3 else col,ms=6,mew=1.6)
            b.text(v+.018,i+dy,f'{v:.3f}',color=col,va='center',size=10)
    b.set_ylim(3.5,-.55)
    b.set_yticks(range(4),['Control','Lower mantle slope','Whole mantle slope','Position-only limit'])
    b.set_xlim(0,.54)
    b.axvline(.50,color=INK,lw=1,ls='--')
    b.text(.49,1.5,'Target  0.50',rotation=90,ha='right',va='center',color=INK)
    b.set_xlabel('Variance reduction, Chambat correction',labelpad=11,color=INK)
    label(.034,.061,'Grey spans S40RTS and Smean2. Open dots bound mixtures of earlier and current positions at fixed depth and mass. They are not simulated runs.',10)
    fig.savefig(OUT/'depth.png',dpi=110)


if __name__=='__main__':
    plot()
