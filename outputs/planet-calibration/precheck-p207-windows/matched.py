"""Matched 90 Ma loading histories, including raw and marine measurements."""
import argparse
import json
import numpy as np
from scripts.earth_windows import OUT
from scripts.earth_event_atlas import save
from draws import rows


def observations(case):
    def read(table):
        return {(r['region'],int(r['age'])):r for r in rows(case+'/'+table+'.csv')
                if r.get('fixed')!='1'}
    region=read('regions')
    depth=read('depth')
    for (k,t),r in region.items():
        v=depth[k,t]
        np.testing.assert_allclose([float(r['raw_wet']),float(r['raw_low']),float(r['z'])],
                                   [float(v['wet']),float(v['low']),float(v['z'])],atol=.001,rtol=0.)
    return depth,region


def contrast(a,b,draw,earliest=30):
    x,y=observations(a),observations(b)
    for k in dict.fromkeys(v[0] for v in x[0]):
        for stop in [earliest,0]:
            table={}
            for i,measure in enumerate([('deficit','km3','below200','below500','wet','low','mae','z','sea','area'),
                                         ('raw_wet','marine_wet','raw_low','marine_low',
                                          'raw_patch','marine_patch','crust','solid','bed','dynamic','thermal')]):
                dates=range(0,stop+1,1 if i==0 else 2)
                for metric in measure:
                    u,v=[[float(d[i][k,t][metric]) for t in dates] for d in [x,y]]
                    table['original_'+metric]=np.mean(u)
                    table['trial_'+metric]=np.mean(v)
                    table[metric]=np.mean(np.subtract(v,u))
            assert abs(table['area'])<1.e-6
            yield dict(draw=draw,region=k,since=stop,**table)


def report(data,path):
    save(path.with_suffix('.csv'),data)
    result=[]
    for k in dict.fromkeys(v['region'] for v in data):
        for t in (30,0):
            group=[v for v in data if v['region']==k and v['since']==t]
            assert len(group)==6
            for key in group[0]:
                if key.startswith(('original_','trial_')) or key in ('draw','region','since'):
                    continue
                diff=np.array([v[key] for v in group])
                result.append(dict(region=k,since=t,metric=key,
                   median_before=np.median([v['original_'+key] for v in group]),
                   median_after=np.median([v['trial_'+key] for v in group]),
                   change=np.median(diff),decrease=np.sum(diff<0.),increase=np.sum(diff>0.),
                   sd=np.std(diff,ddof=1),minimum=diff.min(),maximum=diff.max()))
            if k in ['Australia','Amazon','Parana','Europe']:
                print(k,t,' | '.join(f"{v['metric']} {v['change']:+.3f}/{v['decrease']}"
                      for v in result if v['region']==k and v['since']==t and
                      v['metric'] in ('deficit','mae','wet','low','raw_patch','marine_wet')))
    save(path.with_name(path.name+'-stats.csv'),result)


def run(method):
    data=[]
    for i in range(1,7):
        a=f'redraw-90-{i}'
        b=f'{method}-{i}'
        info=[json.loads((OUT/n/'conditioning.json').read_text()) for n in (a,b)]
        assert info[0]==info[1] and info[0]['draw']==i
        data.extend(contrast(a,b,i))
    report(data,OUT/('matched-'+method))


if __name__=='__main__':
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument('prefix',nargs='?',default='water-90-continuous')
    run(p.parse_args().prefix)
