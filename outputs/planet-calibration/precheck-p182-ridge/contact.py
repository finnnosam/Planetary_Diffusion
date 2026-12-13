"""One observed contact. Rebuild both trajectories from the prescribed stages."""
import json
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
from matplotlib.patches import Patch
import numpy as np
from planet_grid.fields import nearest_nodes, rotation
from ridge import START, LAST, HISTORY, OUT, CubeSphere, rotations
from measure import footprint


def trace(g):
    with np.load(OUT/'forward/input221.npz') as f, np.load(OUT/'transfers/input221.npz') as h:
        r,t = f['rows'],h['rows']
    near = footprint(g)[1][r[:,0].astype(int)]
    keep = near & (r[:,2]==505)&(r[:,3]==2)&(r[:,5]==926)&(r[:,6]==2)
    keep &= (t[:,2]==r[:,4])&(t[:,5]==r[:,7])&(t[:,3]==0)&(t[:,6]==0)
    j = np.flatnonzero(keep)[np.argmax(r[keep,-1])]
    dest,origin,_,_,b,_,_,a,_ = r[j].astype(int)
    with np.load(START/'control/initial.npz') as f:
        ids = list(f['ids'])
    path = [g.xyz[[a,b]]]
    keys = [926,505]
    for row in rotations(ids):
        path.append(np.array([row[ids.index(k)][2]@x for k,x in zip(keys,path[-1])]))
    for age in range(240,221,-1):
        with np.load(HISTORY/'stages'/f'{age:03d}.npz') as f:
            vectors = dict(zip(f['ids'],f['omega'],strict=True))
        path.append(np.array([rotation(vectors[k],np.linalg.norm(vectors[k]))@x
                              for k,x in zip(keys,path[-1])]))
    path = np.array(path)
    assert nearest_nodes(g,path[-1])[0] == origin
    km = g.radius/1000
    gap = np.arccos((path[:,0]*path[:,1]).sum(1).clip(-1,1))*km
    travel = np.arccos((path[1:]*path[:-1]).sum(2).clip(-1,1)).sum(0)*km
    print(a,b,origin,dest, 'km to delivery',np.arccos(path[-1]@g.xyz[dest])*km)
    print('travel',travel,'gap',gap[[0,10,20,29]])
    print('initial/final coordinates',np.degrees(np.arcsin(path[[0,-1],:,2])),
          np.degrees(np.arctan2(path[[0,-1],:,1],path[[0,-1],:,0])))
    (OUT/'contact.json').write_text(json.dumps(dict(sites=[int(a),int(b)],travel=travel.tolist(),
        gap=gap.tolist(),positions=path.tolist(),delivered_km3=r[j,-1]),indent=2))
    return path,gap,travel


def poster(g,path,gap,travel):
    with np.load(OUT/'age_check.npz') as f:
        c,added = np.isnan(f['a']),f['added']
    with np.load(OUT/'attached/initial.npz') as f:
        attached = np.isnan(f['ages'])
    with np.load(LAST/'forward/initial.npz') as f:
        motion = np.isnan(f['ages'])
    mask = np.select([added & ~attached,added,c & motion],[3,2,1],default=0)
    lon,lat = np.radians(np.meshgrid(np.linspace(82,144,930),np.linspace(-17,45,930)))
    xyz = np.stack((np.cos(lat)*np.cos(lon),np.cos(lat)*np.sin(lon),np.sin(lat)),-1)
    idx = nearest_nodes(g,xyz.reshape(-1,3)).reshape(lon.shape)
    colors = ['#cde1ed','#bbbfac','#83b495','#f5ae75']
    labels = ['Ocean','Other continent','Retained additions','Excluded additions']
    paper,ink = '#faf8f3','#17344b'
    fig = plt.figure(figsize=(13,7.6),facecolor=paper)
    def title(x,y,s,size=11,bold=False):
        fig.text(x,y,s,color=ink,va='center',fontsize=size,weight='bold' if bold else 'normal')
    title(.042,.94,'Two pieces of crust on a collision course',22,True)
    title(.042,.887,'The map shows the earlier crust assignment at 250 Ma. Dots mark positions one million years apart under prescribed motion.',12)
    ax = fig.add_axes([.045,.136,.414,.708])
    ax.imshow(matplotlib.colors.to_rgba_array(colors)[mask[idx]],origin='lower',extent=(82,144,-17,45),interpolation='nearest')
    ax.set_xticks([90,110,130],['90° E','110° E','130° E'])
    ax.set_yticks([-10,0,10,20,30,40],['10° S','0°','10° N','20° N','30° N','40° N'])
    ax.spines[:].set_visible(False)
    ax.tick_params(colors=ink,length=0,pad=5)
    ax.grid(color='white',alpha=.4)
    for i,(plate,color) in enumerate([(926,'#a03713'),(505,'#164970')]):
        x = np.degrees(np.arctan2(path[:,i,1],path[:,i,0]))
        y = np.degrees(np.arcsin(path[:,i,2]))
        ax.plot(x,y,color='w',lw=4)
        ax.plot(x,y,color=color,marker='o',ms=4,lw=1.5)
        ax.scatter(x[0],y[0],s=80,color=color,edgecolor='white',zorder=4)
        ax.text(x[0]+3,y[0],f'Plate {plate}',color=color,weight='bold',va='center',fontsize=12)
    ax.annotate('221 Ma',xy=(x[-1],y[-1]),xytext=(91,20),color=ink,fontsize=12,weight='bold',
                arrowprops=dict(arrowstyle='->',color=ink,lw=1.5))
    fig.legend(handles=[Patch(color=c,label=l) for c,l in zip(colors,labels)],ncol=2,loc='center',
               bbox_to_anchor=(.25,.047),frameon=False,labelcolor=ink)
    title(.515,.793,'Distance between column centres',15,True)
    ax = fig.add_axes([.567,.488,.37,.259],facecolor=paper)
    ax.plot(250-np.arange(len(gap)),gap,'o-',ms=4,color='#007367')
    ax.set_xticks([250,245,240,235,230,225,221])
    ax.set_xlim(251,220)
    ax.set_ylim(0,5200)
    ax.set_xlabel('Million years ago',color=ink)
    ax.set_ylabel('Distance (km)',color=ink)
    ax.spines[:].set_visible(False)
    ax.tick_params(colors=ink,length=0,pad=5)
    ax.grid(axis='y',color='#dddcd3')
    title(.515,.353,f'{gap[0]:,.0f} km apart at the start, {gap[-1]:,.0f} km at delivery',15,True)
    title(.515,.269,f'The site on plate 926 travelled {travel[0]:,.0f} km. The one on plate 505\ntravelled {travel[1]:,.0f} km. Material from the first reached the second\nthrough the model’s collision and spreading step.',11.5)
    title(.515,.145,'The earlier coastline rule turned both sites into continental\ncrust. The new rule keeps the orange patch on 926 oceanic.\nThis pair illustrates one part of the collision.',11.5)
    title(.515,.046,'Müller et al. (2019)   /   Rigid plate rotations and starting ocean ages',9)
    fig.savefig(OUT/'contact.png',dpi=115)
    plt.close(fig)


if __name__=='__main__':
    g = CubeSphere(217)
    poster(g,*trace(g))
