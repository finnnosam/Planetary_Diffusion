"""Distance to the first 100 km depth crossing, censoring breaks in observed coverage."""
import numpy as np
from incoming import OUT, offsets, surface
from association import check


def crossing(distance, profile, depth=100.):
    valid = np.logical_and.accumulate(np.isfinite(profile), axis=1)
    hit = valid & (profile >= depth)
    i = np.flatnonzero(hit.any(1) & (profile[:, 0] < depth))
    j = hit[i].argmax(1)
    z = profile[i, j-1]
    fraction = (depth-z)/(profile[i, j]-z)
    out = np.full(len(profile), np.nan)
    out[i] = distance[j-1]+fraction*(distance[j]-distance[j-1])
    return out


def main():
    d = np.arange(50, 601, 10)
    np.testing.assert_allclose(crossing(d[:3], np.array([[60., 80., 120.], [60., np.nan, 120.]])),
                               [65., np.nan])
    for key in ['sam', 'cam']:
        with np.load(OUT/f'{key}.npz') as t:
            xyz = offsets(t['x'], t['normal'], d)
            profile = surface(key, xyz)
            np.testing.assert_array_equal(profile[:, [0, 10, 25, 30, 35]], t['profile'])
            reach = crossing(d, profile[:, :, 0])
            w = t['length']
            block = (np.cumsum(w)-.5*w)//500
            j = np.isfinite(reach)
            print(key, j.sum(), w[j].sum(), 'km, reach p10-50-90', np.nanpercentile(reach, [10, 50, 90]))
            for name, x in [('young', -t['age']), ('relief', t['relief']), ('ridge', t['ridge']),
                            ('plateau', t['plateau'])]:
                k = j & np.isfinite(x)
                print(name, np.round(check(x[k], reach[k], w[k], block[k]), 3))
            np.savez_compressed(OUT/f'{key}-reach.npz', step=t['step'], distance=d,
                                profile=profile, reach=reach)


if __name__ == '__main__':
    main()
