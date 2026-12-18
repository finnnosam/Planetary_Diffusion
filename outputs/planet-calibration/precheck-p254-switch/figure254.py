"""Paired 75–0 Ma changes at both flow resolutions and in both histories."""
import numpy as np
from run254 import OUT, read
from figure245 import plt, INK, BLUE, RUST


def main():
    rows = read(OUT/'paths.csv')
    lookup = {(r['code'],int(r['degree']),r['mode']):float(r['change']) for r in rows}
    fig = plt.figure(figsize=(13,6.7))

    def label(x,y,s,size=10,**kw):
        fig.text(x,y,s,color=INK,fontsize=size,**kw)

    label(.043,.924,'What decides whether old Izanagi rises or sinks?',20,weight='bold')
    label(.043,.87,'Mean depth change from 75 Ma to the present for material subducted beneath plate 380 at 224–200 Ma.',11)
    label(.043,.797,'Boundary before 75 Ma',12,weight='bold')
    label(.043,.75,'250–125 Ma',9)
    label(.149,.75,'125–75 Ma',9)
    modes = {'P':'Partial','T':'Thermal'}
    for i,key in enumerate(['PP','PT','TP','TT']):
        for j,c in enumerate(key):
            label(.043+j*.106,.637-i*.122,modes[c],11)
    changes = np.array(list(lookup.values()))
    left = 100*np.floor((min(changes)-40)/100)
    right = 100*np.ceil((max(changes)+40)/100)
    for p,(code,title) in enumerate([('local','Prescribed Earth'),('EEE','Mapped reconstruction')]):
        x = .262+.378*p
        label(x,.797,title,12,weight='bold')
        ax = fig.add_axes([x,.23,.328,.49])
        ax.set_xlim(left,right)
        ax.set_ylim(3.5,-.5)
        ax.axvspan(left,0,color='#f4f0eb')
        ax.axvline(0,color=INK,lw=1.)
        ax.set_xticks(np.arange(200*np.ceil(left/200),right+1,200))
        ax.set_yticks([])
        ax.spines[:].set_visible(False)
        ax.tick_params(length=0,pad=6,colors=INK)
        ax.set_axisbelow(True)
        ax.grid(axis='x',color='#e0e4e6')
        for i,key in enumerate(['PP','PT','TP','TT']):
            if i:
                ax.axhline(i-.5,color='#e0e4e6',lw=.8)
            for degree,dy,marker in [(8,-.14,'o'),(12,.14,'D')]:
                y = i+dy
                a,b = [lookup[code,degree,key+k] for k in 'PT']
                ax.plot([a,b],[y,y],color='#909da4',lw=1.7)
                for v,col in [(a,BLUE),(b,RUST)]:
                    ax.scatter(v,y,color=col,s=48 if degree==8 else 32,marker=marker,
                               edgecolors='white',linewidths=.6,zorder=3)
        ax.text(.0,1.05,'← Rise',transform=ax.transAxes,color=INK,fontsize=9)
        ax.text(1.,1.05,'Sink →',ha='right',transform=ax.transAxes,color=INK,fontsize=9)
    label(.043,.121,'Boundary after 75 Ma',10,weight='bold')
    for x,text,col in [(.222,'Partial resistance',BLUE),(.399,'Thermal equilibrium with pressure',RUST)]:
        fig.text(x,.119,'●',fontsize=12,color=col)
        label(x+.019,.121,text)
    label(.716,.121,'●  Degree 8       ◆  Degree 12',10)
    label(.043,.058,'Each line joins two runs with the same mantle at 75 Ma. The horizontal scale is in kilometres. Circles and diamonds show two resolutions of the flow.',9.5)
    fig.savefig(OUT/'switch.png',dpi=125)


if __name__=='__main__':
    main()
