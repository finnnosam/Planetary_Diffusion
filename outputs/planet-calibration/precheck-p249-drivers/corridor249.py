"""Resolve the 50–99 Ma driver contribution by proximity to the reconstructed trench."""
import sys
import numpy as np
from run249 import Thermal, PAIRS, NAMES, events, folder, marked, select, windows, save, read
from ages249 import accumulate, younger, parts


def main(name):
    g = Thermal()
    e = events(name,'empty',g)
    age = e.d['burial']
    near = list(marked(e))
    w = [select(e.d,pair)&(age>=50)&(age<100)&test
         for pair,m in zip(PAIRS,near) for test in (m,~m)]
    ans = accumulate(name,g,e,younger(name,g,e,w),8,parts)
    dest = folder(name,'partial')
    rows = []
    for i,(pair,sel) in enumerate(zip(NAMES,near)):
        v = ans[sel&windows(e)].sum(0)
        by_place = v[2:].reshape(2,2,2)[i]*(-1)**i/v[0]
        for j,layer in enumerate(('shallow','deep')):
            a = next(row for row in read(dest/'ages.csv')
                     if row['layer']==layer and row['pair']==pair)
            inside,outside = by_place[:,j]
            np.testing.assert_allclose(inside+outside,float(a['middle']),rtol=0.,atol=.001)
            rows.append(dict(source=name,pair=pair,layer=layer,inside=inside,outside=outside))
    save(dest/'corridor.csv',rows)
    print(rows)


if __name__=='__main__':
    main(sys.argv[1])
