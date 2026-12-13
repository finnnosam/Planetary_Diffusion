"""Spatial union and censored same-column events on two margins, with fixed displacement."""
import json

import numpy as np

from paths import OUT, R, regions
from trench import D, W, predict


def displacement(lat, distance):
    band = np.floor(distance.mean(0)/100.)
    perm = np.arange(len(lat))
    for k in np.unique(band):
        j = np.flatnonzero(band == k)
        j = j[np.argsort(lat[j], kind='stable')]
        perm[j] = np.roll(j, len(j)//2)
    np.testing.assert_array_equal(np.sort(perm), np.arange(len(lat)))
    np.testing.assert_array_equal(band[perm], band)
    return perm


def scores(a, b, hit, weight):
    actual, predicted, correct = (float((v*weight).sum()) for v in (a, b, hit))
    return dict(target=actual, missed=actual-correct, excess=predicted-correct, hit=correct,
                recall=correct/actual if actual else None,
                precision=correct/predicted if predicted else None,
                iou=correct/(actual+predicted-correct) if actual+predicted else None,
                f1=2*correct/(actual+predicted) if actual+predicted else None)


def events(actual, predicted, pairs, weight):
    """Ordered greedy match within one Myr. Pair index is the younger endpoint."""
    a = (actual[:-1] & ~actual[1:]) & pairs[:, None]
    b = (predicted[:-1] & ~predicted[1:]) & pairs[:, None]
    remaining = b.copy()
    hit = np.zeros_like(a)
    for t in np.flatnonzero(pairs):
        for k in range(max(0, t-1), min(t+2, len(pairs))):
            ok = a[t] & ~hit[t] & remaining[k]
            hit[t] |= ok
            remaining[k] &= ~ok
    assert hit.sum() == b.sum()-remaining.sum()
    return scores(a, b, hit, weight)


def reference(ref, names):
    masks = np.stack([ref[name] for name in names])
    valid = np.stack([ref['valid_'+name] for name in names])
    assert not (masks & ~valid[..., None]).any()
    for name, mask, ok in zip(names, masks, valid):
        ts = np.flatnonzero(ok)
        assert np.all(np.diff(ts) == 1)
        assert (mask[ts[1:]] & mask[ts[:-1]]).any(axis=1).all()
        print(name, 'old, young, ever, at youngest, entries, exits', ts[-1], ts[0],
              mask.any(0).sum(), mask[ts[0]].sum(), (mask[ts[:-1]] & ~mask[ts[1:]]).sum(),
              (mask[ts[1:]] & ~mask[ts[:-1]]).sum())
    present = valid.any(0)
    pairs = (valid[:, 1:] == valid[:, :-1]).all(0) & present[1:]
    if 'Southern' in names:
        pairs[4] = False  # Payenia section terminates.
    return masks.any(0), present, pairs


def checks():
    # At 1 Ma, only the two older steps count. One column is supply limited
    # and a polarity change interrupts the second. A later step cannot help.
    side = np.ones((4, 2), bool)
    normal = np.zeros((4, 2, 3))
    normal[:, :, 0] = 1.
    normal[3, 1, 0] = -1.
    retreat = np.array([[100., 100.], [20., 20.], [30., 30.], [0., 0.]])
    incoming = np.full_like(retreat, 25.)
    b, length = predict(np.full_like(retreat, D+40), side, normal, retreat, incoming, horizon=2)
    np.testing.assert_array_equal(length[1], [45., 20.])
    np.testing.assert_array_equal(b[1], [True, False])
    # Two entries flank one prediction. It can match only one of them.
    a = np.array([True, False, True, False])[:, None]
    pairs = np.ones(3, bool)
    assert events(a, ~a, pairs, np.ones(1))['hit'] == 1
    pairs[1] = False
    assert events(a, ~a, pairs, np.ones(1))['hit'] == 0


def main():
    checks()
    g, _, ix, us, _ = regions()
    lat = np.degrees(np.arcsin(g.xyz[ix, 2]))
    weight = g.area[ix]/1e12  # million km²
    with np.load(OUT/'reference.npz') as f:
        ref = dict(f)
    np.testing.assert_array_equal(ref['ix'], ix)
    print('Central intersection', (ref['Altiplano'].any(0) & ref['Puna'].any(0)).sum())
    print('Colombia at 3.5 Ma, shared at 3, 4', ref['mid'].sum(),
          *[(ref['mid'] & ref['Colombian'][t]).sum() for t in [3, 4]])
    print('Southern disappearing at 5 to 4', (ref['Southern'][5] & ~ref['Southern'][4]).sum())
    results = {}
    for past in (True, False):
        label = 'past' if past else 'motion'
        with np.load(OUT/f'{label}.npz') as f:
            motion = dict(f)
        np.testing.assert_array_equal(motion['ix'], ix)
        delta = np.linalg.norm(motion['xyz']-ref['xyz'], axis=-1)*R
        print(label, 'max difference km', delta.max(), 'unlocated', motion['gaps'].sum())
        assert delta.max() < .001
        pred, length = predict(*(motion[k] for k in ['distance', 'side', 'normal', 'retreat', 'incoming']),
                               past=past)
        switches = motion['section'][1:] != motion['section'][:-1]
        results[label] = {}
        for margin, region, names in [
                ('west', us, ['Laramide']),
                ('andes', ~us, ['Southern', 'Peruvian', 'Colombian', 'Puna', 'Altiplano'])]:
            mask, valid, pairs = reference(ref, names)
            assert not mask[:, ~region].any() and not (mask & motion['gaps']).any()
            target = mask[:, region]
            span = slice(np.flatnonzero(valid)[0], np.flatnonzero(valid)[-1]+1)
            perm = displacement(lat[region], motion['distance'][span, region])
            y, w = pred[:, region], weight[region]
            print(margin, valid.sum(), 'frames,', pairs.sum(), 'pairs, shared, distance / length percentiles',
                  motion['shared'][mask].mean(), np.percentile(motion['distance'][mask], [10, 50, 90]),
                  np.percentile(length[mask], [10, 50, 90]))
            print('Target fraction switching sections in prior 12 Myr',
                  np.concatenate([switches[t:t+12].any(0)[mask[t]] for t in np.flatnonzero(valid)]).mean())
            print('Lost to wrong side, near edge, no growth, too short',
                  (mask & ~motion['side']).sum(), (mask & motion['side'] & (motion['distance'] < D-W)).sum(),
                  (mask & motion['side'] & (motion['distance'] >= D-W) & (length == 0)).sum(),
                  (mask & motion['side'] & (length > 0) & (motion['distance'] > D+length)).sum())
            arms = dict(bend=y, moved=y[:, perm], belt=motion['belt'][:, region], arc=motion['arc'][:, region])
            results[label][margin] = {}
            for name, b in arms.items():
                a1, b1 = target[valid], b[valid]
                row = dict(space=scores(a1, b1, a1 & b1, w), entry=events(target, b, pairs, w),
                           exit=events(~target, ~b, pairs, w))
                if valid[0]:
                    row['today'] = scores(target[0], b[0], target[0] & b[0], w)
                results[label][margin][name] = row
                print(name, 'hit missed extra | recall precision IoU F1')
                for k, s in row.items():
                    print(k, *(round(s[key], 4) if s[key] is not None else '-' for key in
                               ('hit', 'missed', 'excess', 'recall', 'precision', 'iou', 'f1')))
    (OUT/'scores.json').write_text(json.dumps(results, indent=2, allow_nan=False), encoding='utf8')


if __name__ == '__main__':
    main()
