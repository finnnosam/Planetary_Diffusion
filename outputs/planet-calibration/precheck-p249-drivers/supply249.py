"""Check the drivers against the same reconstructed place and date."""
import numpy as np
from run249 import OUT, PAIRS, NAMES, SOURCES, data, nearest, select, save


def main():
    ref = data('earth')
    rows = []
    for name in SOURCES:
        d = data(name)
        for pair,label in zip(PAIRS,NAMES):
            same = select(d,pair)
            idx,km = nearest(d,ref,d['burial'],select(ref,pair))
            for lo,hi in [(50,100),(50,75),(75,100),(100,125)]:
                w = (d['burial']>=lo)&(d['burial']<hi)
                p = w&same
                near = w&(km<=150)
                m = near&same
                ix = idx[m]
                def area(j):
                    return d['area'][j].sum()/1.e6
                def mass(j):
                    return d['mass'][j].sum()/1.e19
                def avg(a):
                    return np.average(a,weights=d['area'][m]) if m.any() else None
                dot = (d['direction'][m]*ref['direction'][ix]).sum(1)
                rows.append(dict(source=name,pair=label,lo=lo,hi=hi-1,area=area(p),kg19=mass(p),
                                 near=mass(m),all_near=mass(near),km=avg(km[m]),
                                 angle=avg(np.degrees(np.arccos(dot.clip(-1,1)))),
                                 age=avg(d['age'][m]),ref_age=avg(ref['age'][ix]),
                                 speed=avg(d['speed'][m]*1.e3),ref_speed=avg(ref['speed'][ix]*1.e3)))
    save(OUT/'supply.csv',rows)


if __name__=='__main__':
    main()
