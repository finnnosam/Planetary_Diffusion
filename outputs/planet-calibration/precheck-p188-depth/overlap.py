"""Check missing coverage and how much of the shallow inland surface lies outside the maps."""
import numpy as np
from depths import OUT, regions, contrast


def main():
    g, *_ = regions()
    with np.load(OUT/'columns.npz') as f:
        ix, data, w, lat, d, m = (f[k] for k in ['ix', 'data', 'w', 'lat', 'd', 'mapped'])
    lon = np.degrees(np.arctan2(g.xyz[ix, 1], g.xyz[ix, 0]))
    inland = (d >= 270) & (d < 600)
    good = np.isfinite(data).all(axis=1)
    j = np.flatnonzero(inland & m & good)
    thresholds = []
    for k in range(2):
        p = j[np.argsort(data[j, k])]
        thresholds.append(data[p[np.searchsorted(w[p].cumsum(), .9*w[p].sum())], k])
    shallow = (data[:, :2] <= thresholds).all(axis=1)
    print('Mapped envelope', thresholds)
    for window in [inland, inland & (lat >= -40) & (lat <= 5) & (lon < -60)]:
        a = window & good
        b = a & ~m & shallow
        print('Outside measured', w[a & ~m].sum()/w[window & ~m].sum(),
              'outside qualifying', w[b].sum()/w[a & ~m].sum(),
              'share of qualifying outside', w[b].sum()/w[a & shallow].sum())
        print('Outside Mkm2, nodes and occupied whole latitude bands', w[b].sum(), b.sum(),
              np.unique(np.floor(lat[b])))
        print('Matched', contrast(data, w, lat, d, m, a))


if __name__ == '__main__':
    main()
