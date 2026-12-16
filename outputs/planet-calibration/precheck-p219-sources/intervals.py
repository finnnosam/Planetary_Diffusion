"""Compare Cao maximum transgression to any sampled flooding within each complete interval."""
import numpy as np

from sources import OUT, AGES, grid, load, save, selections, LAND, MOUNTAIN, SEA, ICE
from compare import assign, categories


def intervals():
    a = load('paired',OUT)
    d = load('classes',OUT)
    np.testing.assert_array_equal(a['cells'],d['cells'])
    w = grid(180).area[a['cells']]/1e6
    masks = selections(a['cells'])
    rows = []
    for ics in [False,True]:
        dates, flags, ids = assign(d,ics)
        for t,span in zip(d['dates'],d['spans']):
            start,end = span[2:] if ics else span[:2]
            if start>250:
                continue
            which = dates==t
            assert which.any()
            f = flags[which][0]
            common = np.isfinite(a['pos'][[0,2,3]][:,which,:,0]).all((0,1))
            common &= (ids[which]>0).all(0) & (f!=0) & (f&ICE==0)
            wet = (f & SEA!=0) & (f & (LAND|MOUNTAIN)==0)
            for mode,heights in zip(['raw','marine'],a['z']):
                z = heights[:,which]
                eligible = common & np.isfinite(z).all((0,1))
                x,s = (z<=0).any(1)
                for name,m in masks.items():
                    for strict in [False,True]:
                        k = eligible & m
                        if strict:
                            k &= categories(f)>=0
                        area = w[k].sum()
                        def pct(mask):
                            return 100*w[k&mask].sum()/area if area else None
                        rows.append(dict(region=name,mode=mode,scale='ICS2016' if ics else 'original',
                                         strict=int(strict),map_ma=t,older=start,younger=end,
                                         dates=' '.join(map(str,AGES[which])),area=area,
                                         coverage=100*area/w[m].sum(),atlas=pct(x),cao=pct(wet),sim=pct(s),
                                         extra=pct(~x&~wet&s),missed=pct(x&wet&~s),disputed=pct(x!=wet)))
    save(OUT/'intervals.csv',rows)


if __name__ == '__main__':
    intervals()
