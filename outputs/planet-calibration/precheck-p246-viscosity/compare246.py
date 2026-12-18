"""Separate advected density, lateral stiffness and boundary reactions."""
import csv
import numpy as np
from weak246 import OLD, OUT, PARTIAL, R, RADII, L, prod, rms, save, metrics, compare_depth, OBS
from flow245 import earth
from compare245 import reference, sheet
from limits244 import pieces
from budget244 import gradients
from run246 import tag


def radial(x):
    return PARTIAL.geoid(x),PARTIAL.surface(x)[0]/3300,sheet(x)


def bands(r,x):
    z = (R-r)/1000
    p = pieces(r,x)
    b = pieces(r,x*((z>=2500)&(z<2850))[:,None])
    return dict(middle=p['middle'][0],deep=p['deep'][0],base=b['all'][0])


def read(path):
    with path.open() as f:
        return list(csv.DictReader(f))


def main():
    refs = {}
    for model in ('smean2','s40rts'):
        _,ls = earth.density_loads(model,False,300.)
        refs[model] = bands(R-np.array([z for z,_ in ls])*1e3,np.stack([a for _,a in ls]))
    scores,seismic,split,checks,cohorts = [],[],[],[],[]
    for name in ('continuity','local','earth'):
        def report(arm,x,n,h,s,proxy=True):
            row = dict(source=name,arm=arm,**metrics(n,h),**compare_depth(s)[0])
            for key,o in OBS.items():
                for l in (2,4):
                    row[f'{key}_c{l}'] = prod(n,o,l,l)/rms(n,l,l)/rms(o,l,l)
                    row[f'{key}_err{l}'] = rms(n-o,l,l)
            scores.append(row)
            if proxy:
                for band,a in bands(RADII,x).items():
                    for model,ref in refs.items():
                        b = ref[band]
                        for lo,hi in [(2,2),(4,4),(2,8)]:
                            u,v = rms(a,lo,hi),rms(b,lo,hi)
                            seismic.append(dict(source=name,arm=arm,model=model,band=band,lo=lo,hi=hi,
                                ratio=u/v,corr=prod(a,b,lo,hi)/(u*v),error=rms(a-b,lo,hi),synthetic=u,proxy=v))
        original = reference(name)
        report('original',original,*radial(original))
        filename = f'{name}-volumepartial-48-1-1-8'
        with np.load(OLD/(filename+'.npz')) as f:
            base = f['x']
        report('flow',base,*radial(base))
        if name!='local':
            for arm,folder in [('flow',OLD),('stiff',OUT/tag(name)),('mean',OUT/tag(name,mode='mean'))]:
                for r in read(folder/(filename+'-labels.csv')):
                    if r.pop('run')=='flow':
                        cohorts.append(dict(source=name,arm=arm,**r))
        for path in sorted(OUT.glob(name+'-*/final.npz')):
            folder = path.parent
            arm = folder.name[len(name)+1:]
            _,mode,rings,refine,limit,steps = arm.split('-')
            log = read(folder/f'{name}-volumepartial-48-1-{steps}-{limit}.csv')
            cg = read(folder/'solver.csv')
            assert len(log)==250 and len(cg)==250*int(steps)+1
            check = {k:max(abs(float(r[k])) for r in log) for k in ('error','flow_err','cell_err','return_err')}
            assert max(check.values())<1.e-10
            np.testing.assert_allclose(float(log[-1]['displaced']),float(log[-1]['injected']),rtol=1.e-10)
            check.update({k:max(float(r[k]) for r in cg) for k in ('peak','cold','iterations','residual')})
            with np.load(path) as f:
                x,n,h,s = (f[k] for k in ('x','n','h','s'))
            with np.load(OLD/f'{name}-volumepartial-48-1-{steps}-{limit}.npz') as f:
                a = f['x']
            n0,h0,_ = radial(a)
            checks.append(dict(source=name,arm=arm,**check,deep=log[-1]['deep'],
                               dn=rms(n-n0),dh=rms(h-h0,1,31)))
            report(arm,x,n,h,s)
            same,hs,ss = radial(x)
            report(arm+'-transport',x,same,hs,ss,False)
            for obs,g in gradients(n0,n).items():
                total = 0.
                for key,d in [('transport',same-n0),('stress',n-same)]:
                    split.append(dict(source=name,arm=arm,obs=obs,term=key,metres=rms(d),change=prod(d,g),
                                      deg2=prod(d,g,2,2),deg4=prod(d,g,4,4)))
                    total += prod(d,g)
                o = OBS[obs]
                np.testing.assert_allclose(total,(rms(n0-o)**2-rms(n-o)**2)/rms(o)**2,atol=1.e-10)
    for filename,rows in [('gravity',scores),('seismic',seismic),('split',split),('checks',checks),('cohorts',cohorts)]:
        save(OUT/(filename+'.csv'),rows)


if __name__=='__main__':
    main()
