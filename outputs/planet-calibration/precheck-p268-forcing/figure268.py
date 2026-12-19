"""Compare angular transport, its timing and the two present gravity scores."""
from history268 import OUT,read,np
from figure245 import plt,INK,BLUE,RUST


def plot():
    fig,(left,right) = plt.subplots(1,2,figsize=(14.4,6.4),gridspec_kw={'width_ratios':[1.23,1.]})
    fig.subplots_adjust(left=.085,right=.966,top=.73,bottom=.257,wspace=.55)
    def label(x,y,s,size=10,**kwargs):
        fig.text(x,y,s,size=size,color=INK,**kwargs)
    label(.036,.91,'How the latitude of old slabs changes deep flow',19,weight='bold')
    label(.037,.85,'Prescribed Earth   /   500 Myr histories   /   15 TW net core heat   /   Blue shows local losses and orange shows reconstructed trenches',11)
    for ax,title in [(left,'Effect of horizontal travel on today’s flow'),(right,'Gravity fit today')]:
        ax.spines[['top','right','left']].set_visible(False)
        ax.spines['bottom'].set_color('#aabebe')
        ax.tick_params(length=0,pad=6,colors=INK)
        ax.set_title(title,color=INK,loc='left',pad=21,size=12,weight='bold')
        ax.set_axisbelow(True)
    left.grid(axis='y',color='#dfe6e6')
    left.set_xlim(500,0)
    left.set_xticks([500,400,300,200,100,0],labels=['500 Ma','400','300','200','100','Today'])
    left.set_ylabel('Change in equatorward flow (mm/year)',color=INK,labelpad=10)
    left.axvspan(360,200,color='#e2eee8',zorder=0)
    left.text(280,.89,'360–200 Ma',color='#236b59',size=10,ha='center',transform=left.get_xaxis_transform())
    scores = read(OUT/'scores.csv')
    for code,color,dy in [('local',BLUE,.12),('earth',RUST,-.12)]:
        for mode,style in [('smooth','-'),('half','--'),('coupled',':')]:
            rows = read(OUT/mode/(code+'-history.csv'))
            at = {int(r['age']):float(r['change']) for r in rows if r['step']=='10'}
            ages = np.arange(500,-1,-10)
            y = np.cumsum([at.get(t,0) for t in ages])
            left.plot(ages,y,style,lw=2,color=color)
        for i,mode in enumerate(['smooth','path','refresh','half','coupled']):
            r, = [s for s in scores if s['code']==code and s['case']==mode]
            vals = [float(r[k]) for k in ['chambat','nakiboglu']]
            right.plot(vals,[i+dy]*2,color=color,lw=2)
            right.scatter(vals,[i+dy]*2,s=34,facecolors=[color,'white'],edgecolors=color,zorder=3)
    left.set_ylim(min(-13,left.get_ylim()[0]),1.)
    left.set_xlabel('Age of motion',color=INK,labelpad=10)
    right.set_yticks(range(5),labels=['One Myr','Half paths','Half paths + refresh','Half Myr','Coupled midpoint'])
    right.set_ylim(4.6,-.7)
    right.set_xlim(min(.17,right.get_xlim()[0]),max(.525,right.get_xlim()[1]))
    right.grid(axis='x',color='#dfe6e6')
    right.axvline(.5,color='#236b59',lw=1.5,ls='--')
    right.text(.49,-.35,'Target',ha='right',color='#236b59',size=9)
    right.set_xlabel('Variance reduction, degrees 2–8',color=INK,labelpad=10)
    label(.037,.136,'Left    Slabs buried before 250 Ma, weighted by their surviving mass and present depth at 650–1,700 km. Negative values shift the result poleward.')
    label(.037,.091,'Solid lines use one-Myr steps, dashed lines use half-Myr steps and dotted lines recompute the flow at the predicted midpoint.')
    label(.037,.046,'Right    Filled and open circles show the Chambat and Nakiboglu corrections to EGM2008. The vertical line marks the target for both.')
    fig.savefig(OUT/'forcing.png',dpi=115)


if __name__=='__main__':
    plot()
