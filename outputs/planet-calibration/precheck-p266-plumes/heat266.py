"""Controlled 500 Myr replays with independently accounted initial and entering heat."""
import sys
from pathlib import Path
from math import erf,erfc
sys.path.insert(0,str(Path(__file__).resolve().parents[1]/'precheck-p265-memory'))
from history265 import CODES,supply,file,OUT as LAST,np,run,save
from wall262 import C,UNIT,WALL,KAPPA,LIMIT,wall_volume,inject,Grid,diffuse
from pulse264 import rms

OUT = LAST.parent/'earth-plumes-266'
OUT.mkdir(exist_ok=True)
CASES = dict(control={},low=dict(power=10.),high=dict(power=20.),
             initial=dict(warm=True),uniform=dict(mode='uniform',count=512),
             finer=dict(mode='uniform',count=1024))


def profile(power=15.,contrast=1500.):
    # Invert d[wall_volume(t) * density]/dt = power * UNIT.
    density = WALL*contrast/1500.
    b = power*UNIT/(4*np.pi*C*density)-KAPPA
    assert b>0
    age = KAPPA/np.pi*(C/b)**2
    return age,wall_volume(age)*density


def initial(power=15.,contrast=1500.,levels=64,count=2048,seed=266):
    age,mass = profile(power,contrast)
    a = np.sqrt(4*KAPPA*age)
    def cdf(t):
        # Integrate (C+a*s) erfc(s) from zero to t.
        first = t*erfc(t)-np.expm1(-t*t)/np.sqrt(np.pi)
        second = .5*t*t*erfc(t)+.25*erf(t)-.5*t*np.exp(-t*t)/np.sqrt(np.pi)
        return (C*first+a*second)/(C/np.sqrt(np.pi)+.25*a)
    q = (np.arange(levels)+.5)/levels
    def quantile(v):
        lo,hi = 0.,10.
        for _ in range(50):
            mid = (lo+hi)*.5
            if cdf(mid)<v:
                lo = mid
            else:
                hi = mid
        return mid
    y = a*np.array([quantile(v) for v in q])
    rng = np.random.default_rng(seed)
    p = np.concatenate([inject(rng,count,1.)[0] for _ in q])
    z = np.repeat(LIMIT-y,count)
    return p,z,np.full(len(p),mass/len(p))


def check():
    age,mass = profile()
    dt = .001
    slope = WALL*(wall_volume(age+dt)-wall_volume(age-dt))/(2*dt*UNIT)
    np.testing.assert_allclose(slope,15.,rtol=1.e-8)
    g = Grid()
    # Exact first radial moment of (C+y) erfc(y/a).
    a = np.sqrt(4*KAPPA*age)
    mean = a*(C/4+a/(3*np.sqrt(np.pi)))/(C/np.sqrt(np.pi)+a/4)
    for levels,count in [(64,2048),(128,4096)]:
        p,z,m = initial(levels=levels,count=count)
        np.testing.assert_allclose(m.sum(),mass)
        np.testing.assert_allclose(np.linalg.norm(p,axis=1),1.,atol=1.e-12)
        x = g.loads(p,z,-m)
        error = rms(x.sum(0))/abs(x[:,0].sum())*np.sqrt(4*np.pi)
        print('age, TW Myr, mean gap km, relative lateral rms',age,mass/UNIT,(LIMIT-z).mean()/1000,error)
        assert error<.001
        np.testing.assert_allclose((LIMIT-z).mean(),mean,rtol=.003)
    # An independently sampled layer followed by one Dirichlet step
    # must reproduce the integrated spherical diffusion solution.
    rng = np.random.default_rng(266)
    p,z = inject(rng,524288,age)
    np.testing.assert_allclose((LIMIT-z).mean(),mean,rtol=.004)
    _,_,hit = diffuse(rng,p,z,np.ones(len(p)))
    ratio = 1-hit.mean()+wall_volume(1.)/wall_volume(age)
    exact = wall_volume(age+1.)/wall_volume(age)
    np.testing.assert_allclose(ratio,exact,atol=.001,rtol=0.)
    print('mean gap km, one-step ratio, exact',mean/1000,ratio,exact)


def simulate(code,case):
    assert code in CODES
    opt = CASES[case]
    mode,power = opt.get('mode','limited'),opt.get('power',15.)
    initial_heat = initial(**opt.get('layer',{})) if opt.get('warm') else None
    d = supply(code,500)
    dest = OUT/case
    dest.mkdir(exist_ok=True)
    series = []
    def sample(g,age,x,r,ids,live,hp,hz,hm):
        if age%25:
            return
        assert (live>=0).all() and (live<=1).all() and (hm>=0).all()
        old = d['burial'][ids]>=250
        hot = g.loads(hp,hz,-hm)
        cold = g.loads(r.pos[old],r.z[old],r.mass[old]*live[old])
        series.append((hot,cold))
    count = opt.get('count',2048)
    seed = opt.get('seed',262)
    run(code,mode,seed=str(seed),count=str(count),start_age=500,events=d,folder=dest,snapshot=sample,
        power_tw=power,initial_heat=initial_heat)
    name = dest/f'{code}-{mode}-{seed}-9-1-{count}-open.npz'
    if case=='control':
        with np.load(file(code,500)) as a,np.load(name) as b:
            for k in a.files:
                np.testing.assert_array_equal(a[k],b[k])
    np.savez(dest/(code+'-sources.npz'),split=np.stack(series[::-1]),
             inherited=0. if initial_heat is None else initial_heat[-1].sum(),archive=name.name)


if __name__=='__main__':
    if len(sys.argv)==1:
        check()
    else:
        simulate(*sys.argv[1:])
