"""Length-weighted ranks and along-margin displacement and deletion checks."""
import numpy as np
from incoming import OUT


def rank(a, w):
    _, ix = np.unique(a, return_inverse=True)
    total = np.bincount(ix, weights=w)
    return (np.cumsum(total)-.5*total)[ix]


def rho(a, b, w):
    if np.ptp(a) == 0 or np.ptp(b) == 0:
        return np.nan
    x, y = rank(a, w)-.5*w.sum(), rank(b, w)-.5*w.sum()
    return np.sum(x*y*w)/np.sqrt(np.sum(w*x*x)*np.sum(w*y*y))


def check(x, y, w, block):
    value = rho(x, y, w)
    if not np.isfinite(value):
        return [np.nan]*4
    moved = [rho(np.roll(x, j), y, w) for j in range(1, len(x))]
    omit = []
    for k in np.unique(block):
        keep = block != k
        omit.append(rho(x[keep], y[keep], w[keep]))
    return [value, np.percentile(moved, 95), np.min(omit), np.max(omit)]


def report(t, predictors):
    length = t['length']
    block = np.floor((np.cumsum(length)-.5*length)/500)
    for stop in (5, 3):
        y = t['profile'][:, 2:stop].mean(axis=1)
        good = np.isfinite(y).all(1)
        print('300–400' if stop == 5 else '300', 'complete profiles', good.sum(),
              'km', length[good].sum(), 'mean depth dip uncertainty',
              np.average(y[good], weights=length[good], axis=0).round(1))
        for name, x in predictors.items():
            j = good & np.isfinite(x)
            print(name, 'n, km', j.sum(), round(length[j].sum()), 'depth / dip: rho, shifted p95, omit min max',
                  np.round([check(x[j], -v[j], length[j], block[j]) for v in y.T[:2]], 3).tolist())


if __name__ == '__main__':
    a = np.arange(4)
    assert rho(a, -a, a+1) == -1 and rho(a//2, a//2, a+1) == 1
    for key in ['sam', 'cam']:
        print(key)
        with np.load(OUT/f'{key}.npz') as t:
            report(t, dict(young=-t['age'], relief=t['relief'], ridge=t['ridge'], plateau=t['plateau']))
