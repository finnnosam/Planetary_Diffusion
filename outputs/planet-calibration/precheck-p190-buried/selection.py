"""Identify losses to plate geometry and check selection in the Cocos comparison."""
from collections import Counter

import numpy as np
from parcel import OUT, PROFILES
from association import rho


def main():
    for key in ['sam', 'cam']:
        with np.load(PROFILES/f'{key}.npz') as p, np.load(PROFILES/f'{key}-reach.npz') as r, \
                np.load(OUT/f'{key}.npz') as m:
            print(key)
            w = p['length']
            kept = np.isfinite(m['entry'][:, 0])
            loose = m['loose'][:, 0]
            good = np.isfinite(loose)
            for name, mask in [('kept', kept), ('too far', good & ~kept), ('no dates', ~good)]:
                print(name, mask.sum(), Counter(m['kind'][mask, 0].tolist()))
            if key != 'cam':
                continue
            for y in [-p['profile'][:, 2, 0], -p['profile'][:, 2, 1], r['reach']]:
                j = good & np.isfinite(y) & np.isfinite(m['age0'])
                print('Permissive n, fraction, age score', j.sum(),
                      round(w[j].sum()/w[np.isfinite(y)].sum(), 3), round(rho(-loose[j], y[j], w[j]), 3))
            for mask in [kept, ~kept]:
                j = mask & np.isfinite(r['reach'])
                print('Current age versus reach', j.sum(), round(rho(-p['age'][j], r['reach'][j], w[j]), 3))


if __name__ == '__main__':
    main()
