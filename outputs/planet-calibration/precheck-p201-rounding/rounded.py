"""Explicitly round a fully accumulated hidden column. Check the error per stored field and site."""
from pathlib import Path
from unittest.mock import patch
import json
import sys

import numpy as np

sys.path.insert(0, str(Path(__file__).resolve().parents[1]/'precheck-p200-hidden'))
import paired
import layers
from layers import NAMES


def rounded(before, mass, area, dtype):
    return (before+mass/area[:, None]).astype(dtype)


def trial():
    old = np.array([[18.448148727416992], [1.], [2000.], [0.]], dtype=np.float64)
    area = np.array([2.008e9, 1.e9, 1.5e9, 2.e9])
    step = np.spacing(np.float32(1.))
    inc = np.array([[2.288e-12], [.6*step], [12345.67891], [1.234e-3]])
    result = rounded(old, inc*area[:, None], area, np.float32)
    assert result[0, 0] == old[0, 0]
    initial = np.float32(1.)
    for _ in range(2):
        initial += np.float32(.3*step)
    assert initial == 1. and result[1, 0] == 1.+step
    np.testing.assert_array_equal(result, (old+inc).astype(np.float32))
    print('one rounding', result[:, 0], 'spacing', step)


def store(pl, dest, cap, mass, revised, old, stats, *, update, enable):
    assert (pl.mask[dest] & pl.cont[dest]).all()
    chosen = revised if update else mass
    np.testing.assert_allclose(chosen.sum(0), mass.sum(0), rtol=1.e-9, atol=0.)
    unit = stats['volume_km3']*1.e9/mass[:, 0].sum()
    assert all(getattr(pl, k).dtype == np.float32 for k in NAMES)
    before = np.column_stack([getattr(pl, k)[dest] for k in NAMES])
    single = rounded(old, mass, cap, np.float32)

    def difference(written, request):
        return (written.astype(float)-old)*cap[:, None]-request

    # Compare against repeated additions on the same masses, before any change of transport.
    e0 = difference(before, mass)
    e1 = difference(single, mass)
    bound = np.maximum(1., np.abs(old))*np.finfo(float).eps
    assert np.all(np.abs(e1) <= np.abs(e0) + bound*cap[:, None])
    stats.update(single_abs=(abs(e1).sum(0)*unit).tolist(), multi_abs=(abs(e0).sum(0)*unit).tolist(),
                 different=int((single != before).sum()))
    if enable:
        out = rounded(old, chosen, cap, np.float32)
        for i, name in enumerate(NAMES):
            getattr(pl, name)[dest] = out[:, i]
        received = np.column_stack([getattr(pl, name)[dest] for name in NAMES])
        intended = old+chosen/cap[:, None]
        np.testing.assert_array_equal(received[chosen == 0.], old[chosen == 0.])
        np.testing.assert_array_equal(received, intended.astype(np.float32))
        assert np.all(received >= 0.)
        eps = .5*np.spacing(received).astype(float)+np.finfo(float).eps*np.abs(intended)
        assert np.all(np.abs(difference(received, chosen)) <= cap[:, None]*eps)
    else:
        received = before
    target = mass.sum(0)
    error = np.abs(difference(received, chosen).sum(0))
    assert np.all(error[target == 0.] == 0.)
    rel = error/np.where(target == 0., 1., target)
    stats.update(original_error=float((np.abs(e0.sum(0))/np.where(target == 0., 1., target)).max()),
                 error=float(rel.max()), misses=(rel > 1.e-6).astype(int).tolist(),
                 miss_volume=np.where(rel > 1.e-6, error*unit, 0.).tolist(),
                 actual_abs=(np.abs(difference(received, chosen)).sum(0)*unit).tolist())
    return stats


def path(root, folder, mode, age, stop):
    def assign(*args, **kwargs):
        return store(*args, **kwargs, enable=mode != 'original')
    with patch.object(layers, 'check_plan', assign):
        rows = paired.path(root, folder, mode, age, stop)
    if (age, stop) in paired.direct.CASES and mode == 'original':
        data = json.loads(Path(paired.__file__).with_name('selected.json').read_text())
        control = data[mode][paired.direct.CASES.index((age, stop))]
        assert rows['steps'] == control['steps'] and rows['records'] == control['records']
    return rows


def read(data):
    paired.report({mode: [r['steps'] for r in rows] for mode, rows in data.items()})
    for key, rows in data.items():
        buried = [b for r in rows for b in r['hidden']]
        records = [b for r in rows for b in r['records']]
        print('storage', key, 'buried groups', len(buried), 'different', sum(b['different'] for b in buried))
        for k in ('multi_abs', 'single_abs', 'actual_abs', 'misses', 'miss_volume'):
            print(key, k, NAMES, np.sum([b[k] for b in buried], 0))
        if key == 'both':
            for group in [records, buried]:
                if group:
                    print('travel', sum(b['travel_km']*b['area_km2'] for b in group)/sum(b['area_km2'] for b in group))


def run(root, folder, label):
    filename = Path(__file__).with_name(label+'.json')
    if '--read' in sys.argv:
        read(json.loads(filename.read_text()))
        return
    trials = dict(short=paired.direct.CASES,
                  recurrence=[(t, t-10) for t, _ in paired.direct.CASES],
                  other=[(t, t-10) for t in (240, 180, 40, 20)])
    data = {}
    for age, stop in trials[label]:
        for mode in (['original', 'once', 'both'] if label == 'short' else ['original', 'both']):
            result = path(root, folder, mode, age, stop)
            data.setdefault(mode, []).append(result)
            filename.write_text(json.dumps(data, allow_nan=False))
            print('finished', age, mode, flush=True)
    read(data)


if __name__ == '__main__':
    trial()
    if len(sys.argv) > 1:
        run(Path(sys.argv[1]), sys.argv[2], sys.argv[3])
