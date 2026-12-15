"""Factor matched dates into mean length, length-weighted speed and area-weighted mass."""
import csv
import numpy as np
from scripts.earth_event_atlas import save
from response import SINK


def read(file,name):
    with (SINK/(file+'.csv')).open() as f:
        return {int(v['age']):{k:float(a) for k,a in v.items() if k!='source'}
                for v in csv.DictReader(f) if v.get('source')==name}


def main():
    cases=dict(E3=read('supply-e3','E3'),nodes=read('supply-250','nodes'),contour=read('supply-250','contour'))
    removed=read('removed-250',None)
    stats=[]
    for begin,end in [(250,1),(249,1),(100,1),(40,1),(1,1)]:
        values={}
        for mode,d in cases.items():
            v=[d[t] for t in range(begin,end-1,-1)]
            ref=[cases['E3'][int(r['age'])] for r in v]
            total=lambda k:sum(q[k] for q in v)
            km,km2,kg=map(total,['km','km2','kg'])
            q=np.array([x['kg']/y['kg'] if y['kg'] else np.nan for x,y in zip(v,ref)])
            numbers=np.array([km/len(v),km2/km,kg/(1.e6*km2),kg])
            values[mode]=numbers
            rel=numbers/values['E3']
            assert np.isclose(rel[:3].prod(),rel[3])
            row=dict(first=begin,last=end,name=mode,km=numbers[0],speed=numbers[1],
                     anomaly=numbers[2],kg=kg,km2=km2/len(v),old=total('old')/kg,fast=total('fast')/kg,
                     length_ratio=rel[0],speed_ratio=rel[1],anomaly_ratio=rel[2],kg_ratio=rel[3],
                     over=np.sum(q>=1.5),matched=np.isfinite(q).sum(),median=np.nanmedian(q),
                     consumed=total('consumed')/len(v) if 'consumed' in v[0] else np.nan)
            print(begin,mode,*np.round(numbers[:3],2),f"{kg:.4g}",round(row['km2']),np.round(rel,3),
                  row['over'],round(row['old'],3),round(row['fast'],3),round(row['consumed'],1))
            stats.append(row)
        if len(removed)==250:
            v=[removed[t-1] for t in range(begin,end-1,-1)]
            with np.errstate(invalid='raise'):
                np.testing.assert_allclose([r['km2'] for r in v],
                    [cases['nodes'][t]['consumed'] for t in range(begin,end-1,-1)],atol=1.e-6,rtol=0.)
            kg=sum(r['kg'] for r in v)
            print('consumed',begin,'anomaly',kg/(1.e6*sum(r['km2'] for r in v)),'kg',kg,
                  'ratio',kg/values['E3'][3],*[sum(r[k] for r in v)/kg for k in ('long','past','unseen')])
    save(SINK/'totals.csv',stats)


if __name__=='__main__':
    main()
