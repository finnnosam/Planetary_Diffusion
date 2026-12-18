"""Separate present interface stress from changes in the advected loads."""
import numpy as np
from boundary252 import OUT, save, read, kernels
from compare251 import metrics, places, load


def main():
    rows = []
    for info in read(OUT/'results.csv'):
        name = info['name']
        v = load(OUT/name)
        x = v['x']
        k,p = kernels('sh08',tuple(v['r']))
        for mode,u in [('partial',p),('open',k)]:
            a,h = u.geoid(x),u.surface(x)[0]/3300.
            stats = dict(**metrics(a,h),**places(a))
            if mode==info['mode']:
                np.testing.assert_allclose([a,h],v['y'][:2],atol=1.e-9)
            rows.append(dict(name=name,stress=mode,**stats))
    save(OUT/'split.csv',rows)


if __name__=='__main__':
    main()
