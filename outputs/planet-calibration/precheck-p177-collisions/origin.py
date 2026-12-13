"""Single-step attribution bounds. No omitted-volume run may be used as a terrain candidate."""
from concurrent.futures import ProcessPoolExecutor
import json
from unittest.mock import patch
import numpy as np
from paired import initial, DATA, SEEDS, ROOT, earth_forced


def event(task):
    seed, mode = task
    rows = list(map(json.loads, (DATA/f'base-{seed or "earth"}'/'log.jsonl').read_text().splitlines()))
    target = max(rows[2:], key=lambda r: r['prior_m'])
    node = target['before_node']
    t = int(target['t'])
    s, hosts = initial(seed)
    region = s.g.xyz@s.g.xyz[node] > np.cos(450e3/s.g.radius)

    def advance():
        nonlocal hosts
        if seed:
            s.step()
        else:
            hosts, _ = earth_forced.drive(s, hosts, ROOT/'stages', int(-s.t))
    while s.t < t-2:
        advance()
    def omit(v):
        return np.zeros_like(v)
    with patch.object(s, '_spread_collision', omit if mode == 'omit' else s._spread_collision):
        advance()
    if mode == 'retire':
        s.separate_grids = s.follow_material = True
    read, flow, erosion = s._world_from, s._subduction_thickening, s._erode
    result = dict(seed=seed, mode=mode, node=node, t=t)
    def capture(*a, **kw):
        read(*a, **kw)
        result.update(read_m=float(s.world['thick'][node]), sediment_m=float(s.world['sed'][node]),
                      plate=int(s.owner[node]))
    def after(th):
        result['flow_m'] = float(th[node])
        return flow(th)
    def erode(th):
        result['before_m'] = float(th[node])
        cut, dep = erosion(th)
        result['cut_m'] = float(-cut[node])
        return cut, dep
    with (patch.object(s, '_world_from', capture), patch.object(s, '_subduction_thickening', after),
          patch.object(s, '_erode', erode)):
        advance()
    if mode == 'base':
        assert s.z_last.max() == target['prior_m'] and s.z_last.argmax() == node
    assert s.t == t
    result.update(center=float(s.z_last[node]), local=float(s.z_last[region].max()),
                  global_m=float(s.z_last.max()), committed=float(s.state()['elevation_m'][node]))
    print(seed, mode, t, round(result['local']), round(result['center']), flush=True)
    (DATA/f'event-{seed}-{mode}.json').write_text(json.dumps(result, allow_nan=False))


if __name__ == '__main__':
    tasks = [(seed, m) for seed in SEEDS for m in ['base', 'omit']]+[(0, 'retire')]
    with ProcessPoolExecutor(6) as pool:
        list(pool.map(event, tasks))
