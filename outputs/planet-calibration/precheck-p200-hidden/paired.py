"""Paired stress tests without changing the authoritative historical solver."""
import json
from pathlib import Path
import sys
from unittest.mock import patch

from planet_tectonics.plates import PlateSim
from layers import exposed, buried
sys.path.insert(0, str(Path(__file__).resolve().parents[1]/'precheck-p199-recipient'))
import events
from events import direct
from read import report


def path(root, folder, mode, age, stop):
    extra = []
    original = PlateSim._carry_hidden

    def carry(sim, small):
        return buried(sim, small, original, extra, mode)

    def remap(sim, small, k, j, big, sh, active):
        return exposed(sim, small, k, j, big, sh, mode)

    with patch.object(PlateSim, '_carry_hidden', carry), patch.object(events, 'remap', remap):
        steps, records = events.path(root, folder, age, stop, mode)
    if (age, stop) in direct.CASES and mode in ('original', 'capacity'):
        old = json.loads(Path(events.__file__).with_name('selected.json').read_text())[mode]
        ref = old[direct.CASES.index((age, stop))]
        assert steps == ref['steps'] and records == ref['records']
    return dict(steps=steps, records=records, hidden=extra)


def summarize(data):
    report({m: [r['steps'] for r in windows] for m, windows in data.items()})
    for mode, windows in data.items():
        print(mode, 'transports')
        for kind in ['records', 'hidden']:
            items = [item for r in windows for item in r[kind]]
            if not items:
                continue
            total = sum(i['area_km2'] for i in items)
            active = mode in (('dual', 'both', 'capacity') if kind == 'records' else ('hidden', 'both'))
            travel = sum(i['travel_km']*i['area_km2'] for i in items)/total if active else 0.
            print(kind, len(items), 'travel', travel, 'storage', max(i.get('error', 0.) for i in items))
            print({k: round(sum(i[k] for i in items), 1) for k in ('area_km2', 'volume_km3', 'over_km2',
                   'moved_km2', 'moved_km3', 'beyond_km2') if active or not k.startswith('moved')})
            if active:
                for k in ('before', 'after'):
                    i = max(items, key=lambda r: r[k])
                    print(k, i[k], i['age'], i['src'], i['dst'])


def run(root, folder, name, cases, modes):
    out = Path(__file__).with_name(name+'.json')
    data = {}
    for start, stop in cases:
        for mode in modes:
            rows = path(root, folder, mode, start, stop)
            data.setdefault(mode, []).append(rows)
            out.write_text(json.dumps(data, allow_nan=False))
            print('finished', start, mode, flush=True)
    summarize(data)


if __name__ == '__main__':
    name = sys.argv[3]
    if '--read' in sys.argv:
        summarize(json.loads(Path(__file__).with_name(name+'.json').read_text()))
    else:
        cases = direct.CASES
        modes = ['original', 'capacity', 'dual', 'hidden', 'both']
        if name == 'recurrence':
            cases = [(a, a-10) for a, _ in cases]
            modes = ['original', sys.argv[4]]
        elif name == 'independent':
            cases = [(a, a-10) for a in (240, 180, 40, 20)]
            modes = ['original', sys.argv[4]]
        run(Path(sys.argv[1]), sys.argv[2], name, cases, modes)
