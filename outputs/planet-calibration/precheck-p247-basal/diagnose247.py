"""Budget thermal transfer and attribute the geoid residual by depth and sign."""
import numpy as np
from profiles247 import (OUT, R, RADII, L, rms, prod, save, PROFILES, MODELS, OBS,
                         seismic, observed, score, response, places, kernels)
from compare247 import archive, read, band
from compare233 import positive
from run247 import filename
from thermal247 import conduction, PER_J, SEC, mf


def detail(key,r,c,h,rows,corrections,shapes):
    # Split the net anomaly relative to its layer mean at the same angular
    # bandwidth as tomography. Keep source fields separate for comparison.
    a = c+h
    plus = positive(a)
    k = kernels('sh08',tuple(r))[1]
    n = k.geoid(a)
    for model in MODELS:
        z,fast,slow = observed(model)
        j = kernels('sh08',tuple(R-z*1e3))[1]
        ref = seismic('sh08',model)['signed'][0]
        a0 = band(k,a,1700,2500)
        b0 = band(j,fast+slow,1700,2500)
        for label,o in OBS.items():
            g = (2*o-n-ref)/prod(o,o)
            for degree in range(2,9):
                u,v = rms(a0,degree,degree),rms(b0,degree,degree)
                size = .5*(v-u)*(a0/u+b0/v)
                pattern = .5*(v+u)*(b0/v-a0/u)
                np.testing.assert_allclose((size+pattern)[L==degree],(b0-a0)[L==degree],atol=1.e-9)
                shapes.append(dict(run=key,model=model,obs=label,degree=degree,ratio=u/v,
                    alignment=prod(a0,b0,degree,degree)/(u*v),size=prod(g,size,degree,degree),
                    pattern=prod(g,pattern,degree,degree)))
        for part,x,y in [('fast',plus,fast),('slow',a-plus,slow),('cold',c,fast),('hot',h,slow),
                         ('net',a,fast+slow)]:
            for lo,hi in [(300,660),(660,1000),(1000,1700),(1700,2500),(2500,3000),
                          (1700,2850),(300,3000)]:
                u,v = band(k,x,lo,hi),band(j,y,lo,hi)
                info = dict(run=key,model=model,part=part,lo=lo,hi=hi)
                norm = rms(u)*rms(v)
                rows.append(dict(**info,ratio=rms(u)/rms(v),difference=rms(v-u),
                                 corr=prod(u,v)/norm if norm else None,**places(v-u)))
                if part in ('fast','slow') and (lo,hi) not in [(1700,2850),(300,3000)]:
                    for label,o in OBS.items():
                        g = (2*o-n-ref)/prod(o,o)
                        corrections.append(dict(**info,obs=label,delta=prod(g,v-u),
                              **{'l'+str(l):prod(g,v-u,l,l) for l in range(2,9)},**places(v-u)))
        for label,o in OBS.items():
            items = [a for a in corrections if a['run']==key and a['model']==model and a['obs']==label]
            assert len(items)==10
            check = dict(delta=(rms(n-o)**2-rms(ref-o)**2)/prod(o,o),**places(ref-n))
            for col,target in check.items():
                np.testing.assert_allclose(sum(row[col] for row in items),target,atol=1.e-8)


def main():
    rows,corrections,heat,labels,shapes = [],[],[],[],[]
    for p in PROFILES:
        for s in ('continuity','earth'):
            for r in read(OUT/p/(filename(s)+'-geometry.csv')):
                labels.append(dict(profile=p,source=s,**r))
    for path in sorted((OUT/'thermal').glob('*.npz')):
        key = path.stem
        s,mode,n,dr,steps,l = key.split('-')
        log = read(path.with_suffix('.csv'))
        assert len(log)==250*int(steps)
        last = log[-1]
        with np.load(path) as f:
            y,c,h,r = [f[col] for col in ('y','cold','hot','r')]
        p = mode.partition('_')[2] or 'sh08'
        np.testing.assert_allclose(response(kernels(p,tuple(r))[1],c+h),y,atol=1.e-8)
        control = erase = warm = None
        if mode.startswith('core') or mode=='passive':
            faces = np.linspace(R-300.e3,mf.CMB_RADIUS_M,52*int(dr)+1)
            control = conduction(faces,int(steps))[0]
            erase,warm = [(float(last[col])-float(log[-2][col]))*int(steps)/(SEC*PER_J*1.e12)
                          for col in ('cooling','warming')]
            np.testing.assert_allclose(erase+warm,float(last['power']),atol=1.e-9)
        heat.append(dict(run=key,power=last['power'],recent=np.mean([float(row['power']) for row in log
                            if float(row['t'])<20]),conduction=control,erased=erase,warm=warm,
                         wall=last.get('wall_K'),error=max(float(row[col])
                            for row in log for col in ('hot','cold','cell','volume')),**score(y)))
        if mode=='raw':
            with np.load(archive('sh08',s).with_suffix('.npz')) as f:
                y0 = response(kernels('sh08')[1],f['x'])
                np.testing.assert_allclose(y,y0,atol=1.e-6)
        if (n,dr,steps,l)==('48','1','1','8') and p=='sh08':
            detail(key,r,c,h,rows,corrections,shapes)
    save(OUT/'shape.csv',shapes)
    for name,table in [('cohorts',labels),('heat',heat),('sign',rows),('attribution',corrections)]:
        save(OUT/(name+'.csv'),table)


if __name__=='__main__':
    main()
