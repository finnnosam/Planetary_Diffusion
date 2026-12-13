"""Replay only the affected interval, recording material and world withdrawals in metres."""
import argparse
import json

import numpy as np

from earth_trace import original_return, OUT, ROOT, drive, small, resume, monitor


def instrument(s):
    snapshots = {}
    def watch(name, before, after):
        original = getattr(s, name)
        def wrapped(*args, **kw):
            if before:
                before(*args, **kw)
            result = original(*args, **kw)
            if after:
                after(result)
            return result
        setattr(s, name, wrapped)

    def world(_):
        snapshots.clear()
        snapshots.update(after_transfer=small(s), read=s.world['thick'].copy(),
                         debits=[], inputs={}, contributions={})
        for k, (ws, cs, wt) in s._tent.items():
            if not len(ws):
                continue
            p = s.plates[k]
            for i in np.flatnonzero(snapshots['read'][ws] < 10):
                ids = np.unique(cs[i])
                snapshots['inputs'][int(ws[i])] = [[p.id, int(j), float(p.thick[j]),
                    float(wt[i, cs[i] == j].sum())] for j in ids]

    def before_sub(remaining):
        snapshots['post_flow'] = remaining.copy()

    def before_erosion(th):
        snapshots['post_tectonic'] = th.copy()

    def before_write(dth, *args, **kwargs):
        snapshots['delta'] = dth.copy()

    watch('_world_from', None, world)
    watch('_rift', None, lambda result: snapshots.update(rift=result.copy(), initial=s.world['thick'].copy()))
    watch('_subduction_thickening', before_sub, lambda result: snapshots.update(sub=result.copy()))
    watch('_erode', before_erosion, lambda result: snapshots.update(erosion=result[0].copy()))
    watch('_update_rasters', before_write, None)

    original = s._tent_return
    def returned(k, pl, wn, delta, name, geom):
        j, inc = original(k, pl, wn, delta, name, geom)
        if name != 'thick':
            return j, inc
        ws, cs, weights = s._tent[k]
        fl, wt, has, _, reached, W = geom
        for i in np.flatnonzero((pl.thick[j]+inc < 10) & (inc < 0)):
            site = j[i]
            readers = np.flatnonzero((cs == site).any(axis=1))
            events = [dict(node=int(ws[r]), share=float(fl[r, cs[r]==site].sum()),
                           above_floor_m=float(fl[r]@pl.thick[cs[r]]),
                           delta=float(delta[ws[r]])) for r in readers]
            rec = dict(plate=pl.id, site=int(site), center=int(wn[site]), before=float(pl.thick[site]),
                       change=float(inc[i]), after=float(pl.thick[site]+inc[i]), reached=bool(reached[i]),
                       requests=events, center_delta=float(delta[wn[site]]))
            snapshots['debits'].append(rec)
        return j, inc
    s._tent_return = returned
    return snapshots


def explain(s, snap):
    nodes = {int(np.argmin(s.world['thick'])), 107436}
    nodes.update(snap['inputs'])
    for row in snap['debits']:
        nodes.add(row['center'])
        nodes.update(x['node'] for x in row['requests'])
    details = {}
    for i in sorted(nodes):
        details[i] = dict(cont=bool(s.world['cont'][i]), new=bool(s.new_crust[i]),
                          **{k:float(x[i]) for k,x in snap.items() if isinstance(x, np.ndarray)},
                          final=float(s.world['thick'][i]))
    return dict(age=int(-s.t), after_transfer=snap['after_transfer'], debits=snap['debits'],
                inputs=snap['inputs'], nodes=details, after_step=small(s))


@original_return()
def run(start, end):
    s, hosts = resume(start)
    expected = [json.loads(r) for r in (ROOT/'forced/history.jsonl').read_text().splitlines()]
    snap = instrument(s)
    with (OUT/f'depletion{start}.jsonl').open('w') as log:
        for age in range(start-1, end-1, -1):
            hosts, _ = drive(s, hosts, ROOT/'stages', age+1)
            row = monitor(s, s.state())
            for k, v in row.items():
                assert expected[250-age][k] == v, (age, k, v)
            info = explain(s, snap)
            print(json.dumps(info), file=log, flush=True)
            print(age, row['minimum'], len(info['debits']), len(info['after_step']), flush=True)


if __name__ == '__main__':
    parser = argparse.ArgumentParser()
    parser.add_argument('start', type=int)
    parser.add_argument('end', type=int)
    args = parser.parse_args()
    run(args.start, args.end)
