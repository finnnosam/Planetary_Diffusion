"""Show both reconstructions and both gravity corrections against independent targets."""
from run258 import OUT,read
from figure245 import INK,RUST,BLUE,plt


def main():
    data = {(r['code'],r['key']):r for r in read(OUT/'results.csv')
            if r['n']=='48' and r['key']==r['end']}
    labels = {'P':'Partial  /  free slip','full':'Partial  /  surface motion',
              'buriedP':'Partial  /  motion at 80 km','T':'Pressure  /  free slip',
              'dynamic':'Pressure  /  surface motion','buriedT':'Pressure  /  motion at 80 km'}
    fig,axes = plt.subplots(1,3,figsize=(13.5,6.1))
    fig.subplots_adjust(left=.205,bottom=.19,right=.974,top=.72,wspace=.17)
    def text(x,y,s,size=11,c=INK,**kw):
        fig.text(x,y,s,fontsize=size,color=c,**kw)
    text(.035,.915,'Imposing plate motion improves gravity only with partial resistance',18,weight='bold')
    text(.035,.851,'Present day after 250 Myr    /    48 latitude rows    /    Each row pairs a 660 km boundary law with a surface condition',11)
    text(.035,.78,'●  Prescribed Earth',11,BLUE,weight='bold')
    text(.201,.78,'●  Reconstructed trenches',11,RUST,weight='bold')
    text(.468,.78,'Green marks the independent targets',11,'#287157')
    for ax,title,fields,xlim,ticks,target in zip(axes,
            ['Geoid variance reduction','660 km depth spread (km)','Relief RMS (m)'],
            [('nakiboglu_VR','chambat_VR'),('cap_km',),('long_m','rms')],
            [(-.04,.541),(0,17),(0,520)],[[0,.1,.2,.3,.4,.5],[0,4,8,12,16],[0,100,200,300,400,500]],
            [(0.50,.541),(7.65,7.65),(150,300)],strict=True):
        ax.set(xlim=xlim,ylim=(5.55,-.55),xticks=ticks,yticks=[])
        ax.set_title(title,loc='left',size=12,color=INK,weight='bold',pad=10)
        ax.spines[:].set_visible(False)
        ax.tick_params(colors=INK,length=0,pad=6)
        ax.grid(axis='x',color='#e3e9ed',lw=.8)
        ax.axvspan(*target,color='#daf1e5')
        ax.axvline(target[0],color='#287157',ls='--',lw=1.2)
        for i,(key,label) in enumerate(labels.items()):
            if ax==axes[0]:
                ax.text(-.046,i,label,ha='right',va='center',transform=ax.get_yaxis_transform(),
                        color=INK,size=10.5)
            ax.axhline(i+.5,color='#c4cfd7' if i==2 else '#e3e9ed')
            for code,color,y in [('local',BLUE,i-.13),('EEE',RUST,i+.13)]:
                xs = [float(data[code,key][f]) for f in fields]
                ax.plot(xs,[y]*len(xs),color=color,lw=2,marker='o',ms=6)
                if len(xs)>1:
                    ax.plot(xs[0],y,'o',ms=6,mfc='white',mec=color,mew=1.6)
    text(.035,.073,'Open and filled circles show Nakiboglu and Chambat gravity corrections, or long and full relief bands. The measured depth spread is 7.65 km.',10)
    fig.savefig(OUT/'boundary.png',dpi=125)
    plt.close(fig)


if __name__=='__main__':
    main()
