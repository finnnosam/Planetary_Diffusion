"""Separate the pressure response, temperature response and sampling of the transition."""
import numpy as np
from audit259 import (OUT,LAST,base,L,CODES,KEYS,path,save,thermal,evaluate,sites,
                      cap_filter,DRHO,D,mf,shift,RHO,G)


def cap(s,xyz,radius=10,limit=31):
    weights = cap_filter(radius) if radius else 1.
    return mf.synthesis(-s*weights*(D<=limit)/(DRHO*1.e3),31,xyz)


def deviation(z):
    return z-z.mean()


def main():
    grid = base.Thermal(48,1,L)
    xyz,depth = sites()
    obs = deviation(depth)
    area = np.broadcast_to(grid.area,grid.shape[1:])/(4*np.pi)
    stage = np.load(LAST/'vel.npy')[1:2]
    rows,regional = [],[]
    for code in CODES:
        for key in KEYS:
            with np.load(path(code,key)) as f:
                x = f['x'][:1]
                cold = f['free'][0]+f['upper'][0]
                free = f['free'][0]
                upper = f['upper'][0]
                p,t = f['p'][0],f['t'][0]
            z = thermal(grid,cold)
            zero = z*0
            def pressure(x,h,v=None):
                return evaluate(grid.r,x,h[None],'T',v)[0][0,2]
            direct = pressure(0*x,z)
            mechanical = pressure(x,zero)
            motion = pressure(0*x,zero,stage)
            fixed = pressure(x,z,0*stage)
            moving = pressure(x,z,stage)
            np.testing.assert_allclose(direct+mechanical,t,atol=.01,rtol=1.e-5)
            np.testing.assert_allclose(fixed+motion,moving,atol=.01,rtol=1.e-5)
            linear = pressure(x,thermal(grid,cold,True))
            suspended = pressure(0*x,thermal(grid,upper))
            admitted = pressure(0*x,thermal(grid,free))
            row = dict(code=code,key=key,mean_K=(cold*area).sum(),peak_K=cold.max(),
                       cold_pct=100*(area*(cold>=350)).sum(),obs=obs.std())
            fields = dict(partial=p,thermal=z,thermal_adjusted=direct,pressure=mechanical,
                          fixed=fixed,motion=motion,equilibrium=t,moving=moving,linear=linear,
                          upper=suspended,admitted=admitted)
            caps = {}
            for name,s in fields.items():
                v = deviation(cap(s,xyz))
                caps[name] = v
                row[name] = v.std()
                row[name+'_corr'] = np.corrcoef(v,obs)[0,1]
            for name in ('partial','equilibrium'):
                s = fields[name]
                row[name+'_point'] = cap(s,xyz,0).std()
                row[name+'_24'] = cap(s,xyz,10,24).std()
                row[name+'_global'] = mf.spectrum(s*cap_filter(10)/DRHO/1000,31)[1:].sum()**.5
                row[name+'_rmse'] = np.mean((caps[name]-obs)**2)**.5
            row['thermal_pressure_corr'] = np.corrcoef(caps['thermal_adjusted'],caps['pressure'])[0,1]
            row['residual'] = np.max(abs(caps['equilibrium']-caps['thermal_adjusted']-caps['pressure']))
            rows.append(row)
            for i,v in enumerate(obs):
                regional.append(dict(code=code,key=key,site=i,observed=v,**{k:u[i] for k,u in caps.items()}))
    save(OUT/'phase.csv',rows)
    save(OUT/'wang.csv',regional)
    print('thermal ceiling km',-shift(350)/1.e3,'pressure per km (MPa)',RHO*G/1000)


if __name__=='__main__':
    main()
