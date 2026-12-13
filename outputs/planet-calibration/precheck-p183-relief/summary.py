"""Equal-date comparisons. Native areas in million km², atlas errors in points and m."""
import json
import numpy as np
from read import CASES, AGES, MODES, NAMES, OUT
from history import metrics


def collapse(rows):
    r = rows[0]
    if isinstance(r,dict):
        return {k:collapse([v[k] for v in rows]) for k in r}
    return np.mean(rows,axis=0)


def frame(data,mode):
    result = {}
    for k,d in data.items():
        row = d[mode]
        row = dict(**row,errors=metrics(d['atlas'],mode))
        row['net_new_low'] = row['final_low']-row['stayed']
        for key in ('hit','any','large','moderate','moved','both','quiet'):
            row['share_'+key]=100*row['new_'+key]/row['grew']
        result[k] = row
    a,g,b,m = [result[k]['drowned'] for k in ('actual','geographic','dyn','movement')]
    result['pattern_change'] = [a-g,m-b]
    result['plate_motion'] = [g-b,a-m]
    return result


def report(data,mode,ages):
    r = collapse([frame(data[t],mode) for t in ages])
    a = r['actual']
    for key in ('cont matched exposed moderate large moved','high high_traced high_mixed high_unknown high_ocean grew',
                'share_hit share_any share_moderate share_large share_moved share_both share_quiet',
                'initial_low stayed drowned rose final_low'):
        print(key,*np.round([a[k] for k in key.split()],2))
    print('pattern, motion',np.round(r['pattern_change'],3),np.round(r['plate_motion'],3))
    print('high, drowned, stayed, other low, all low, land / absolute errors incl. enclosed and disagreement')
    for k in CASES:
        x = r[k]
        print(k,*np.round([x[c] for c in ('high','drowned','stayed','net_new_low','final_low','land')],2),
              '/',*np.round(x['errors'],2))
    return r


def main():
    results = {}
    for n in NAMES:
        data = {t:json.loads((OUT/n/f'{t}.json').read_text()) for t in AGES}
        for window,dates in [('early',AGES[:1]),('later',AGES[1:])]:
            for mode in MODES:
                key = f'{n}-{window}-{mode}'
                print(key)
                results[key] = report(data,mode,dates)
    (OUT/'summary.json').write_text(json.dumps(results,indent=2,default=list,allow_nan=False))


if __name__=='__main__':
    main()
