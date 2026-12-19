"""Outer-layer viscosity contrast and the separate Earth torque balance."""
import numpy as np
from audit259 import (OUT,LAST,base,L,CODES,path,save,thermal,velocities,evaluate,
                      budget,score,PROFILES,TW)
from planet_reviews.force_balance_earth import evaluate_params,solve,F_RP


def torque():
    m = evaluate_params()
    a = m['Am']
    cb,beta,sp,cs,su,cc = m['prm']
    results = []
    for k,v in [('raw',solve(a,m['prm'],m['K'])),('torque',m['w']),('bird',m['w_obs'])]:
        w = np.concatenate([v[i] for i in range(m['K'])])
        pull,push,suction = [gain*w@a[name]/TW for name,gain in [('S',sp),('P',F_RP),('U',su)]]
        basal = cb*w@(a['D']+beta*a['K'])@w/TW
        slab = cs*w@a['Z']@w/TW
        collision = cc*w@a['X']@w/TW
        drive = pull+push+suction
        net = drive-basal-slab-collision
        if k=='raw':
            assert abs(net)<1.e-9
        results.append(dict(name=k,pull=pull,push=push,suction=suction,drive=drive,
                            basal=basal,slab=slab,collision=collision,net=net))
    save(OUT/'torque.csv',results)


def main():
    torque()
    grid = base.Thermal(48,1,L)
    depth,eta = PROFILES['sh08']
    PROFILES['continuation'] = depth,np.r_[eta[:-1],eta[-2]]
    motions = dict(free=None,stage=np.load(LAST/'vel.npy')[1],**velocities())
    rows = []
    for code in CODES:
        for key,law in [('full','P'),('dynamic','T')]:
            with np.load(path(code,key)) as f:
                x = f['x']
                z = np.stack([thermal(grid,c) for c in f['free']+f['upper']])
            for profile in ('sh08','continuation'):
                for name,v in motions.items():
                    y,w = evaluate(grid.r,x[:1],z[:1],law,None if v is None else v[None],profile)
                    rows.append(dict(code=code,key=key,profile=profile,forcing=name,
                                     **budget(w,0,1,24),**score(y[0])))
                stage = np.load(LAST/'vel.npy')[np.maximum(1,np.arange(0,251,5))]
                _,w = evaluate(grid.r,x,z,law,stage,profile)
                save(OUT/f'{code}-{key}-{profile}.csv',
                     [dict(age=i*5,**budget(w,i,1,24)) for i in range(len(x))])
    save(OUT/'layer.csv',rows)


if __name__=='__main__':
    main()
