"""Separate volume-conserving experiments on initial chemistry and circulation."""
import time
from base271 import OUT, LAST, np, save, supply, areas, R, mf, UNIT, sys, CODES
from volume270 import Cells, Exchange, injection, transport, check, Events, DIP, upper, THICK, D


def events(code, cycles):
    d = supply(code,500)
    d['area'] = areas(code,d)
    older = d['burial']>=250
    # Carry even slow attached inputs across each cycle boundary.
    for k,v in d.items():
        extra = [v[older]+250*j if k in ('burial','confirmation') else v[older]
                 for j in range(1,cycles+1)]
        d[k] = np.concatenate([v,*extra])
    return d


def layer(g):
    r = g.faces
    a = np.minimum(r,r[-1]+300.e3)
    fraction = np.diff(a**3)/np.diff(r**3)
    c = np.broadcast_to(fraction[:,None,None],g.shape).copy()
    np.testing.assert_allclose((g.volume*c).sum(),4*np.pi/3*((r[-1]+300.e3)**3-r[-1]**3),rtol=1.e-12)
    return c


def chemistry(g,c):
    # Intrinsic excess density is already local. Cancel the thermal factor.
    depth = (R-.5*(g.faces[1:]+g.faces[:-1]))/1000
    return g.loads(c*(24.9/mf.thermo_ratio(depth))[:,None,None])


def run(code,case,n,*,data=None,years=500):
    n = int(n)
    cycles = {'control':0,'basal':0,'limited':0,'reservoir':0,'once':1,'twice':2}[case]
    if data is None:
        assert code in CODES
        data = events(code,cycles)
        years += 250*cycles
    g = Cells(n,52)
    key = f'{code}-{case}-{n}'
    e = Events(code,data)
    theta = 660.e3/np.tan(DIP)/R
    e.bins = g.bin(np.cos(theta)*data['pos']+np.sin(theta)*data['direction'])
    ex = Exchange(g)
    rock,cold,hot = np.zeros((3,*g.shape))
    basal = case in ('basal','limited','reservoir')
    upper_volume = 4*np.pi/3*(R**3-g.faces[0]**3)
    if basal:
        c = layer(g)
        initial = (g.volume*c).sum()
        assert np.abs(chemistry(g,c)).max()<1.e-6
    incoming = lost = supplied = exported = displaced = removed = 0.
    max_c = np.max(data['mass']/(data['area']*THICK))
    log,series = [],[]
    start = time.monotonic()
    x = np.zeros((len(g.g.r),len(D)),complex)
    for t in range(years-1,-1,-1):
        vol,m = injection(g,e,t,1.)
        faces = g.flow(x)
        incoming += vol.sum()
        supplied += m.sum()
        if vol.any():
            extra = ex.flux(vol)
            displaced -= extra[0][0].sum()
            np.testing.assert_allclose(displaced,incoming,rtol=1.e-10)
            for f,v in zip(faces,extra):
                f += v
        rate,defect = check(faces,g.volume,g.layer,vol)
        assert defect<1.e-10
        sub = max(1,int(np.ceil(rate/.45)))
        dt = 1./sub
        for _ in range(sub):
            if case in ('limited','reservoir'):
                ambient = removed/upper_volume if case=='reservoir' else 0.
                assert 0.<=ambient<=1.
                lost += transport(rock,g.volume,faces,dt,carrier=1.-c)[0]
                removed += transport(c,g.volume,faces,dt,ambient=ambient)[0]
            elif basal:
                # Minmod slopes of 1-rock are exactly opposite those of rock.
                # Split that residual transfer between basal and ordinary mantle.
                removed += transport(c,g.volume,faces,dt,carrier=1.-rock)[0]
            if case not in ('limited','reservoir'):
                lost += transport(rock,g.volume,faces,dt)[0]
            exported += transport(cold,g.volume,faces,dt)[0]-transport(hot,g.volume,faces,dt)[0]
            rock[g.layer] += vol*dt/g.volume[g.layer]
            cold[g.layer] += m*dt/g.volume[g.layer]
        absorbed,emitted,wall = g.conduct(cold,hot)
        assert min(rock.min(),cold.min(),hot.min())>=-1.e-12
        assert rock.max()<=1.+1.e-10 and cold.max()<=max_c*(1.+1.e-10)
        parent = (rock*g.volume).sum()
        thermal = ((cold-hot)*g.volume).sum()
        error = max(abs(parent+lost-incoming)/max(1.,incoming),
                    abs(thermal+exported+15*(years-t)*UNIT-supplied)/max(UNIT,supplied))
        x = g.loads(cold-hot)+upper(g,e,t)
        chem = np.zeros_like(x)
        extra = {}
        if basal:
            total = (c*g.volume).sum()
            error = max(error,abs(total+removed-initial)/initial)
            assert c.min()>=-1.e-12 and (c+rock).max()<=1.+1.e-10
            chem = chemistry(g,c)
            x += chem
            extra = dict(remaining=total/initial,exported=removed/initial,
                         bottom=(g.volume*c*layer(g)).sum()/initial,combined=(c+rock).max())
        assert error<1.e-10 and np.isfinite(x).all()
        if t%5==0:
            series.append(x)
        log.append(dict(ma=t,rock=parent,added=incoming,lost=lost,peak=rock.max(),thermal=thermal,
                        warm=(hot*g.volume).sum()/UNIT,supplied=supplied,export=exported,
                        absorbed=absorbed/UNIT,emitted=emitted/UNIT,wall=wall,error=error,
                        defect=defect,**extra))
        if t%50==0:
            print(key,t,round(time.monotonic()-start,1),flush=True)
    arrived = e.enter>=0
    np.testing.assert_allclose(incoming,data['area'][arrived].sum()*THICK,rtol=1.e-10)
    np.testing.assert_allclose(supplied,data['mass'][arrived].sum(),rtol=1.e-10)
    if years<500:
        assert incoming>0
        return log
    series = np.stack(series[::-1])
    if case=='control' and n in (32,48):
        with np.load(LAST/f'{code}-exchange-{n}-52.npz') as orig:
            np.testing.assert_array_equal(series,orig['x'])
    save(OUT/(key+'.csv'),log)
    np.savez(OUT/(key+'.npz'),x=series,chem=chem,hot=g.loads(-hot),
             basal=c if basal else np.empty(0))


if __name__=='__main__':
    run(*sys.argv[1:])
