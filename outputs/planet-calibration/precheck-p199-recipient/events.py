"""Apply the receiver-area rule to changing partitions alone. Keep ordinary production merges."""
import json
from pathlib import Path
import sys
from unittest.mock import patch

from capacity import remap
sys.path.insert(0, str(Path(__file__).resolve().parents[1]/'precheck-p197-direct'))
import direct
from read import report


def apply(sim, hosts, labels, vectors, log, active):
    orig = sim._merge_shares

    def shares(small, k, j, free, big):
        sh, live = orig(small, k, j, free, big)
        item = remap(sim, small, k, j, big, sh, active)
        if item:
            item.update(age=int(-sim.t))
            log.append(item)
        return sh, live

    with patch.object(sim, '_merge_shares', shares):
        return direct.ORDINARY(sim, hosts, labels, vectors)


def path(root, folder, age, stop, mode):
    records = []

    def move(sim, hosts, labels, vectors, kind, row):
        assert kind == mode
        return apply(sim, hosts, labels, vectors, records, mode != 'original')

    with patch.object(direct, 'direct', move):
        steps = direct.path(root, folder, age, stop, mode)
    assert all(max(row['crust'], row['sediment']) < 1.e-6 and row['minimum'] > 0. for row in steps)
    return steps, records


def review(data):
    short = {}
    for key in data:
        short[key] = [r['steps'] for r in data[key]]
        items = [item for r in data[key] for item in r['records']]
        print(key, 'welds', len(items))
        if items:
            total = sum(i['area_km2'] for i in items)
            print({k: round(sum(i[k] for i in items), 2) for k in ('donors', 'orphan', 'area_km2', 'volume_km3',
                   'over_km2', 'excess_km3', 'moved_km2', 'moved_km3', 'beyond_km2', 'under_km2')})
            print('travel km', sum(i['area_km2']*i['travel_km'] for i in items)/total,
                  'step max', max(i['steps'] for i in items))
            for k in ('max_ratio', 'after_ratio', 'before', 'after'):
                r = max(items, key=lambda x: x[k])
                print(k, r[k], 'from', r['age'], r['src'], r['dst'])
    report(short)


def run(root, folder, out, longer):
    cases = [(age, age-10) for age, _ in direct.CASES] if longer else direct.CASES
    ref = json.loads((Path(direct.__file__).parent/'recurrence.json').read_text())['original']
    data = {}
    for i, (age, stop) in enumerate(cases):
        for mode in ('original', 'capacity'):
            steps, records = path(root, folder, age, stop, mode)
            assert records
            if mode == 'original':
                assert steps == ref[i][:age-stop]
            data.setdefault(mode, []).append(dict(steps=steps, records=records))
            out.write_text(json.dumps(data, allow_nan=False))
    review(data)


if __name__ == '__main__':
    out = Path(__file__).with_name(sys.argv[3]+'.json')
    if '--read' in sys.argv:
        review(json.loads(out.read_text()))
    else:
        run(Path(sys.argv[1]), sys.argv[2], out, '--long' in sys.argv)
