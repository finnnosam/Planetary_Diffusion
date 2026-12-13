"""Matched depth, dip and reach tests. Positive ranks support flattening."""
import numpy as np
from parcel import PROFILES, OUT
from association import check, rho


def main():
    for key in ['sam', 'cam']:
        print(key)
        with np.load(PROFILES/f'{key}.npz') as p, np.load(PROFILES/f'{key}-reach.npz') as r, \
                np.load(OUT/f'{key}.npz') as m:
            for f in [r, m]:
                np.testing.assert_array_equal(p['step'], f['step'])
            w = p['length']
            block = (np.cumsum(w)-.5*w)//500
            controls = dict(seton=-p['age'], modern=-m['age0'])
            age = m['entry'][:, 0]
            tests = dict(entry=-age, cooled=-age-m['first'][:, 0], mean=-m['entry'].mean(1),
                         consistent=np.where(m['mismatch'][:, 0] <= 1, -age, np.nan))
            targets = dict(depth=-p['profile'][:, 2, 0], dip=-p['profile'][:, 2, 1], reach=r['reach'])
            for metric, y in targets.items():
                valid = np.isfinite(y)
                print(metric, 'count, length fraction, rho, displaced p95, deletion range')
                print('speed on measured steps', valid.sum(),
                      np.round(check(p['speed'][valid], y[valid], w[valid], block[valid]), 3))
                paired = valid & np.isfinite(age) & np.isfinite(m['age0']) & np.isfinite(p['age'])
                if paired.sum() < 20 or w[paired].sum() < .7*w[valid].sum():
                    print('Insufficient overlap')
                print('Entry vs modern', round(rho(-age[paired], controls['modern'][paired], w[paired]), 3))
                for name, x in {**controls, **tests}.items():
                    j = paired & np.isfinite(x)
                    print(name, j.sum(), round(w[j].sum()/w[valid].sum(), 3),
                          np.round(check(x[j], y[j], w[j], block[j]), 3))


if __name__ == '__main__':
    main()
