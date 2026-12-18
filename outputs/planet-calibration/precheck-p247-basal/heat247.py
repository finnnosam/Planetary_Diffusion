"""Close the basal boundary, then switch on diffusion and core heat independently."""
import sys
import numpy as np
from thermal247 import Thermal, WALL, PER_J, SEC
from profiles247 import OUT, mf, save, score, response
from run245 import Events, Exchange, injection, transport, check


def run(source,mode,n=48,refine=1,steps=1,degree=8):
    mode,_,profile = mode.partition('_')
    assert mode in ('raw','open','closed','diffuse','core','flux','passive')
    folder = OUT/'thermal'
    folder.mkdir(exist_ok=True)
    label = mode+'_'+profile if profile else mode
    key = f'{source}-{label}-{n}-{refine}-{steps}-{degree}'
    g = Thermal(n,refine,degree,mode in ('open','raw'),profile or 'sh08')
    e = Events(source)
    e.bins = g.bin(e.d['cross'])
    exchange = Exchange(g)
    cold,hot = np.zeros((2,*g.shape))
    supplied = export = injected = displaced = cooling = warming = hot_exit = 0.
    dt = 1./steps
    rows = []
    for tick in range(steps*250):
        start = 250-tick*dt
        t = start-dt
        driving = cold if mode=='passive' else cold-hot
        x = g.thermal(driving,degree,mode!='raw')+g.incoming(e,start,degree)
        q = g.flow(x)
        cfl,defect = check(q,g.volume)
        assert defect<1.e-10
        vol,heat = injection(g,e,t,dt)
        extra = exchange.flux(vol)
        injected += vol.sum()*dt
        displaced -= extra[0][0].sum()*dt
        for v,w in zip(q,extra):
            v += w
        cfl,err = check(q,g.volume,g.layer,vol)
        assert err<1.e-10
        sub = max(1,int(np.ceil(dt*cfl/.45)))
        assert sub<1000
        for _ in range(sub):
            export += sum(transport(cold,g.volume,q,dt/sub))
            cold[g.layer] += heat*(dt/sub)/g.volume[g.layer]
            if mode in ('core','flux','passive'):
                hot_exit += sum(transport(hot,g.volume,q,dt/sub))
        supplied += heat.sum()*dt
        before = cooling+warming
        if mode in ('core','passive'):
            cooling -= g.conduct(cold,dt,0.)
            warming += g.conduct(hot,dt,WALL)
        elif mode=='flux':
            g.conduct(cold,dt)
            g.conduct(hot,dt)
            amount = 15.e12*SEC*dt*PER_J
            hot[-1] += (amount/(4*np.pi))*g.area/g.volume[-1]
            warming += amount
        elif mode=='diffuse':
            g.conduct(cold,dt)
        power = (cooling+warming-before)/(dt*SEC*PER_J*1e12)
        assert min(cold.min(),hot.min())>=0.
        if mode in ('core','passive'):
            assert hot.max()<=WALL*(1+1.e-10)
        errors = dict(cold=abs((cold*g.volume).sum()+export+cooling-supplied)/max(supplied,1.),
                      hot=abs((hot*g.volume).sum()+hot_exit-warming)/max(warming,1.),
                      volume=abs(displaced-injected)/max(injected,1.),cell=max(err,defect))
        assert max(errors.values())<1.e-10
        wall = 1500.
        if mode=='flux':
            mean = ((hot[-1]-cold[-1])*g.area).sum()/(4*np.pi)
            wall *= (mean+amount/dt/(2*g.radial[-1].sum()*2*n))/WALL
        rows.append(dict(t=t,power=power,sub=sub,supplied=supplied,export=export,cooling=cooling,
                         warming=warming,hot_exit=hot_exit,**errors))
        if mode=='flux':
            rows[-1]['wall_K'] = wall
        if t%50==0:
            print(key,t,sub,round(power,3),flush=True)
    np.testing.assert_allclose(supplied,e.d['mass'][e.enter>=0].sum(),rtol=1.e-12)
    a = g.thermal(cold,31,mode!='raw')+g.incoming(e,0,31)
    b = -g.thermal(hot,31)
    y = response(g.p,a+b)
    np.savez(folder/(key+'.npz'),cold=a,hot=b,r=g.r,y=y)
    save(folder/(key+'.csv'),rows)
    r = score(y)
    print(key,*(round(r[k],3) for k in ('chambat_VR','nakiboglu_VR','chambat_correlation',
                                        'geoid_m','pacific','indian','rms','long_m')))


if __name__=='__main__':
    run(*sys.argv[1:3],*map(int,sys.argv[3:]))
