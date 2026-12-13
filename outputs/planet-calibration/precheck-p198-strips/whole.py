"""Build standard branch checkpoints while measuring the exact development references."""
from contextlib import ExitStack
import json
from pathlib import Path
import sys
from unittest.mock import patch

import numpy as np

from planet_tectonics.plates import PlateSim
from scripts import preview_branch as branch
from measure import BASE, arc_extension, arc_strips, summarize


build = branch.simulate


def traced(seed, cache, source, years, changes):
    assert source.resolve() == BASE.resolve() and years == 40 and changes is None
    rows, steps, merges = [], [], []
    src = source/f'seed{seed}/snapshots'
    extend, strips = PlateSim._backarc_extension, PlateSim._backarc_strips
    advance, erode, merge = PlateSim.step, PlateSim._erode, PlateSim.merge

    def take(sim, *a):
        return arc_extension(sim, lambda *args: extend(sim, *args), rows, *a)

    def place(sim):
        arc_strips(sim, lambda: strips(sim), rows)

    def joined(sim, big, small):
        before = max(float(p.thick[p.mask].max(initial=0.)) for p in (big, small))
        merge(sim, big, small)
        merges.append(dict(t=int(sim.t), plates=[big.id, small.id], start=before,
                           after=float(big.thick[big.mask].max(initial=0.))))

    def erosion(sim, th):
        cut, deposits = erode(sim, th)
        steps[-1].update(before=float(sim.z_last.max()), cut=float(-cut.min()))
        return cut, deposits

    def step(sim):
        if sim.t == -250.:
            with np.load(src/'t-0250.0.npz') as saved:
                branch.check(saved, sim.state(), seed)
        steps.append(dict(t=int(sim.t+1)))
        advance(sim)
        st = sim.state()
        steps[-1].update(peak=float(st['elevation_m'].max()), minimum=float(st['crust_thickness_m'].min()))
        if sim.t < -40 and sim.t % 10 == 0:
            with np.load(src/f't{sim.t:+07.1f}.npz') as saved:
                branch.check(saved, st, seed)
        if sim.t % 50 == 0:
            print('checked', seed, int(sim.t), 'Ma', len(rows), 'segments', flush=True)

    with ExitStack() as stack:
        # This probe has one fixed pre-strip reference, including in
        # Windows child processes after a change to the live default.
        stack.enter_context(patch.dict(branch.PARAMS, backarc_strip='any'))
        for key, fun in dict(step=step, _backarc_extension=take, _backarc_strips=place,
                             _erode=erosion, merge=joined).items():
            stack.enter_context(patch.object(PlateSim, key, fun))
        result = build(seed, cache, source, years, changes)
    assert [r['t'] for r in steps] == list(range(-249, 1))
    assert result['verified_saves'] == 9
    print('verified', seed, flush=True)
    summarize(rows, 10000.)
    (cache/f'audit-{seed}.json').write_text(json.dumps(dict(steps=steps, strips=rows, merges=merges),
                                                     allow_nan=False, default=int))
    return result


def report(cache):
    assert json.loads((cache/'verified.json').read_text())['source'] == str(BASE.resolve())
    for seed in range(1001, 1007):
        assert branch.digest(cache/f'seed{seed}.npz') == json.loads((cache/f'seed{seed}.json').read_text())['sha256']
        data = json.loads((cache/f'audit-{seed}.json').read_text())
        steps, rows, merges = data['steps'], data['strips'], data['merges']
        prefix = json.loads(Path(__file__).with_name(f'seed{seed}.json').read_text())
        assert prefix == [r for r in rows if r['t'] <= -240]
        print('seed', seed, 'pre, cut, final, hidden extremes, max after weld')
        print(*(round(max(r[k] for r in steps), 2) for k in ('before', 'cut', 'peak')),
              sum(r['before'] > 8850. >= r['peak'] for r in steps), max((r['after'] for r in merges), default=0.))
        for title, a in [('early', prefix), ('rest', rows[len(prefix):]), ('all', rows)]:
            print(title, end=' ')
            summarize(a, 10000.)


if __name__ == '__main__':
    if len(sys.argv) > 1:
        report(Path(sys.argv[1]))
    else:
        with patch.dict(branch.PARAMS, backarc_strip='any'), patch.object(branch, 'simulate', traced):
            branch.main(['--build', str(BASE)])
