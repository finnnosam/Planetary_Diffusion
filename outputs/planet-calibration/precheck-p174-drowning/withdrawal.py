"""Capture true continental loss groups and test the new debit on a local fork."""
import argparse
from contextlib import nullcontext
import json
import numpy as np

from earth_trace import original_return, OUT, ROOT, drive, small, resume, monitor


def losses(s, k, pl, wn, delta, geom):
    ws, cs, _ = s._tent[k]
    fl, wt, has, J, r, W = geom
    e = pl.thick.astype(float)
    idx = pl.cont[J]
    material = (fl*e[cs]).sum(axis=1)
    ok = has & (material > 0)
    lw = np.where(ok, np.clip(delta[ws]/np.where(ok, material, 1.), -1., 0.), 0.)
    debit = np.bincount(cs.ravel(), weights=(wt*lw[:, None]).ravel(), minlength=e.size)
    j = J[idx]
    base = np.where(r[idx], -e[j]*debit[j]/W[idx], np.clip(-delta[wn[j]], 0., e[j]))
    a = s.g.area
    m = s._tent_type[k]
    target = -float((a[ws[m]]*(lw*material)[m]).sum())
    initial = (base*a[j]).sum()
    if initial > 0 and target > initial:
        ratio = target/initial
        bad = (base > 0) & (base*ratio >= e[j])
        if bad.any():
            active = base > 0
            return dict(ids=j[active], thickness=e[j[active]], debit=base[active], area=a[j[active]],
                        target=target, ratio=ratio, hits=j[bad])


def run(end, mode):
    s, hosts = resume(85)
    expected = [json.loads(r) for r in (ROOT/'forced/history.jsonl').read_text().splitlines()]
    original = s._tent_return
    def traced(k, pl, wn, delta, name, geom):
        J, changes = original(k, pl, wn, delta, name, geom)
        if name=='thick' and pl.cont[J].any():
            group = losses(s, k, pl, wn, delta, geom)
            if group:
                e, area = group['thickness'], group['area']
                remain = pl.thick[J]+changes
                print(s.t, pl.id, 'donors', len(e), 'hits', group['hits'], 'ratio', group['ratio'],
                      'requested fraction', group['target']/(area@e), 'min', remain[pl.cont[J]].min(), flush=True)
                np.savez_compressed(OUT/f'{mode}{int(-s.t)}-{pl.id}.npz', **group)
        return J, changes
    s._tent_return = traced
    prior = OUT/'corrected.jsonl'
    check = {r['t']: r for r in map(json.loads, prior.read_text().splitlines())} if mode=='final' else {}
    with (OUT/f'{mode}.jsonl').open('x') as f:
        for age in range(84,end-1,-1):
            hosts, event = drive(s, hosts, ROOT/'stages', age+1)
            st = s.state()
            row = monitor(s, st)
            if mode=='original' or age>=82:
                for k,v in row.items():
                    assert v == expected[250-age][k], (age,k,v)
            rec = dict(**row, tiny=small(s), short_km3=s.erosion_totals['return_shortfall_thick_m3']/1e9,
                       crust_delta=event['crust_delta_km3'])
            if -age in check:
                assert rec == check[-age], (age, rec, check[-age])
            print(json.dumps(rec), file=f, flush=True)
            print(age, row['minimum'], len(rec['tiny']), flush=True)


if __name__=='__main__':
    parser = argparse.ArgumentParser()
    parser.add_argument('mode', choices=('original','corrected','final'))
    parser.add_argument('end', type=int)
    args = parser.parse_args()
    with original_return() if args.mode=='original' else nullcontext():
        run(args.end, args.mode)
