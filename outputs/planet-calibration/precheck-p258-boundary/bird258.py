"""Independent modern imposed velocities and geoid response at fixed density."""
import numpy as np
from run258 import OUT,R,save,base,L,dest,CODES
from profiles247 import prod,score,OBS
from lid258 import Lid,D
from motion258 import project,UNIT
from planet_reviews.force_balance_earth import earth_plates,earth_omega


def velocity():
    g,pid,names,_ = earth_plates()
    omega = earth_omega(g,pid,names)
    assert pid.min()>=0
    v = np.cross(np.array([omega[k] for k in range(len(names))])[pid],g.xyz)*R
    bird = project(g,v*UNIT)/UNIT
    stage = np.load(OUT/'vel.npy')[1]
    def dot(a,b):
        return prod(D*(D+1)*a,b,1,31)*UNIT**2
    stats = []
    for kind,x,y in zip(('poloidal','toroidal'),bird,stage):
        stats.append(dict(kind=kind,bird=dot(x,x)**.5,stage=dot(y,y)**.5,
                          difference=dot(x-y,x-y)**.5,corr=dot(x,y)/(dot(x,x)*dot(y,y))**.5))
    save(OUT/'velocity.csv',stats)
    return bird[0]


def main():
    g = base.Thermal(48,1,L)
    v = velocity()
    rows = []
    for key in ('full','dynamic','buriedP','buriedT'):
        lid = Lid(g,key)
        for code in CODES:
            for source in ('P','T',key):
                with np.load(dest(code,48,source)/'result.npz') as f:
                    x,s = f['x'],f['T'][2]
                    ref = f['T' if lid.pressure else 'P']
                for name,u in [('stage',lid.velocity(1)[0]),('bird',v*lid.radius/R)]:
                    y = lid.endpoint(x,u,s)
                    row = dict(code=code,key=key,source=source,name=name,**score(y))
                    for k,o in OBS.items():
                        parts = [prod(y[0]-ref[0],2*o-y[0]-ref[0],i,i)/prod(o,o) for i in range(2,9)]
                        start = 1-prod(o-ref[0],o-ref[0])/prod(o,o)
                        np.testing.assert_allclose(start+sum(parts),row[k+'_VR'],atol=1.e-10)
                        row.update({k+'_delta':sum(parts),**{k+str(i+2):b for i,b in enumerate(parts)}})
                    rows.append(row)
    save(OUT/'bird.csv',rows)


if __name__=='__main__':
    main()
