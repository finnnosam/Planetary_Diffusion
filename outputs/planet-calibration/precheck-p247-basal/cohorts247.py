"""First moment, horizontal spread and basal exposure of dated matched material."""
import sys
from unittest.mock import patch
import numpy as np
from run247 import profile_run, OLD, OUT, run245, R, save
import labels245


def geometry(pos,m):
    p = (m.ravel()@pos.reshape(-1,3))/m.sum()
    axis = p/np.linalg.norm(p)
    a = np.arccos(np.clip(pos@axis,-1,1))*R/1000.
    return axis,np.sqrt((a*a*m).sum()/m.sum())


class Cohorts(labels245.Labels):
    def __init__(self,folder):
        self.folder = folder
        self.history = np.zeros(2)

    def move(self,g,c,q,dt):
        self.history += (self.fields[:2,-7:]*g.volume[-7:]).sum((1,2,3))*dt
        super().move(g,c,q,dt)

    def finish(self,g,c,key):
        super().finish(g,c,key)
        e = self.e
        lon,theta = np.meshgrid(np.arange(2*g.n)*g.delta,(np.arange(g.n)+.5)*g.delta)
        pos = np.stack([np.sin(theta)*np.cos(lon),np.sin(theta)*np.sin(lon),np.cos(theta)],axis=2)
        rows = []
        for i,pair in enumerate(('Farallon','Izanagi')):
            mass = self.weights[i]*e.d['mass']*(e.enter>=0)
            start,spread = geometry(e.d['cross'],mass)
            grid = self.fields[i]*g.volume
            for band,m in [('all',grid.sum(0)),('base',grid[-7:].sum(0))]:
                end,sigma = geometry(pos,m)
                rows.append(dict(pair=pair,band=band,admitted=mass.sum(),remaining=m.sum()/mass.sum(),
                    basal_myr=self.history[i]/mass.sum(),initial_km=spread,spread_km=sigma,
                    shift_km=np.arccos(np.clip(start@end,-1,1))*R/1e3,
                    lon=np.degrees(np.arctan2(end[1],end[0])),lat=np.degrees(np.arcsin(end[2]))))
        save(self.folder/(key+'-geometry.csv'),rows)


if __name__=='__main__':
    profile,name = sys.argv[1:]
    folder = OUT/profile
    # Load the archived reference for sh08 without writing to that archive.
    def redirect(path,rows):
        save(folder/path.name,rows)
    with profile_run(profile,folder),patch.multiple(labels245,save=redirect,OUT=OLD if profile=='sh08' else folder):
        list(run245.replay(name,'volumepartial',labels=Cohorts(folder)))
