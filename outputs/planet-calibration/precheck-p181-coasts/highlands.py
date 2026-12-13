"""Plot the measured footprint of high terrain and its recurrence."""
import json
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
from matplotlib.colors import ListedColormap
from matplotlib.patches import Circle, Patch
import numpy as np
from planet_grid.fields import nearest_nodes
from planet_grid.paths import OUTPUTS
from masks import OUT, CubeSphere


def closeup(g, centre, z):
    # North up, azimuthal equidistant. Each pixel takes its nearest native value.
    direction = g.xyz[centre]
    east = np.cross([0., 0., 1.], direction)
    east /= np.linalg.norm(east)
    north = np.cross(direction, east)
    x,y = np.meshgrid(*[np.arange(-249.5,250.) * 1000/g.radius]*2)
    r = np.hypot(x,y)
    points = (np.cos(r)[..., None] * direction +
              np.sinc(r/np.pi)[..., None] * (x[..., None]*east + y[..., None]*north))
    nodes = nearest_nodes(g, points.reshape(-1,3)).reshape(x.shape)
    return np.searchsorted([4000,5000,6000,7000,8000,8850],z[nodes],side='left')


def main():
    g = CubeSphere(217)
    rows = json.loads((OUT/'resolution.json').read_text())
    paper, ink = '#faf8f2','#17344b'
    colors = ['#e2e7e5','#a3c8bf','#53978f','#f5ca6a','#e78d43','#c14534','#68163f']
    bins = ['≤4','4–5','5–6','6–7','7–8','8–8.85','>8.85 km']
    names = ['original-slabs','full-slabs','forward-slabs']
    labels = ['Original start','Full exchange','With motion check']
    lines = ['#626b86','#b84e17','#007668']
    fig = plt.figure(figsize=(12,9), facecolor=paper)

    def title(x,y,s,size=11,bold=False,ha='left',color=ink):
        fig.text(x,y,s,fontsize=size,weight='bold' if bold else 'normal',color=color,ha=ha,va='center')

    title(.045,.95,'How broad is the high ground?',22,True)
    title(.045,.904,'Each window spans 500 km around the highest cell. The circle marks a 100 km radius. All three use the same grid.')
    for i,(name,label) in enumerate(zip(['earth',*names[1:]],['Modern Earth',*labels[1:]])):
        if name == 'earth':
            row = rows['earth']
            with np.load(OUTPUTS/'planet-reference/earth-n217.npz') as f:
                z = f['elevation_m']
        else:
            row = rows[name]['221']
            z = np.zeros(g.size)
            with np.load(OUT/'extension'/name/'peak221.npz') as f:
                z[f['loc']] = f['z']
        cx = .19 + i*.31
        title(cx,.852,label+('' if i==0 else '  ·  221 Ma'),13,True,'center',ink if i==0 else lines[i])
        ax = fig.add_axes([cx-.129,.483,.258,.344])
        ax.imshow(closeup(g,row['node'],z),extent=(-250,250,-250,250),origin='lower',
                  cmap=ListedColormap(colors),interpolation='nearest',vmin=0,vmax=6)
        for color,w in (('white',2.5),(ink,1.2)):
            ax.add_patch(Circle((0,0),100,fc='none',ec=color,lw=w))
        ax.set_axis_off()
        title(cx,.458,f"Highest cell   {row['peak_m']:,.0f} m",12,True,'center')
        title(cx,.428,f"Over 6 km in circle   {row['circle_over6000_km2']:,.0f} km²",10,False,'center')
    fig.legend(handles=[Patch(color=c,label=l) for c,l in zip(colors,bins)],ncol=7,loc='center',
               bbox_to_anchor=(.5,.381),frameon=False,labelcolor=ink)
    title(.045,.321,'Highest cell over time',14,True)
    ax = fig.add_axes([.087,.085,.84,.208],facecolor=paper)
    for height,label in [(8850,'Check'),(rows['earth']['peak_m'],'Earth')]:
        ax.axhline(height/1000,ls='--',color=ink,lw=1,alpha=.6)
        ax.text(209.7,height/1000,label,va='center',color=ink,fontsize=9)
    for name,label,c in zip(names,labels,lines):
        ax.plot([int(a) for a in rows[name]],[r['peak_m']/1000 for r in rows[name].values()],
                color=c,label=label,marker='o',ms=4,lw=1.8)
    ax.set(xticks=[238,234,230,226,221,217,213,210],xlim=(238,210),ylim=(4,10.2))
    ax.set_xlabel('Million years ago',color=ink)
    ax.set_ylabel('Elevation (km)',color=ink)
    ax.tick_params(colors=ink,length=0,pad=6)
    ax.spines[:].set_visible(False)
    ax.grid(axis='y',alpha=.2)
    ax.legend(loc='lower right',bbox_to_anchor=(1,1.025),frameon=False,ncol=3,labelcolor=ink)
    fig.savefig(OUT/'highlands.png',dpi=145)


if __name__ == '__main__':
    main()
