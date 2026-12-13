"""Published Slab2 surfaces at the modern endpoints of the pass 187 paths."""
from pathlib import Path
import sys

import h5py
import numpy as np

from planet_earth.manifest import CHECKSUMS, sha256
from planet_grid.paths import DATA, OUTPUTS

sys.path.insert(0, str(Path(__file__).resolve().parent.parent/'precheck-p187-slabs'))
from paths import OUT as PREVIOUS, regions
from trench import predict

OUT = OUTPUTS/'earth-depth-188'
NAMES = ['Peruvian', 'Southern', 'Colombian']


def surface(region, xyz):
    """Nearest point, no interpolation into missing regions. Depth positive down."""
    import json
    sums = json.loads(CHECKSUMS.read_text())
    lon = np.degrees(np.arctan2(xyz[..., 1], xyz[..., 0])) % 360
    lat = np.degrees(np.arcsin(xyz[..., 2].clip(-1, 1)))
    fields = []
    for key in ['dep', 'dip', 'unc']:
        file, = [k for k in sums if k.startswith(f'Slab2/{region}_slab2_{key}_')]
        assert sha256(DATA/file) == sums[file]
        with h5py.File(DATA/file) as f:
            x, y, z = (f[k][:] for k in 'xyz')
        assert z.shape == (len(y), len(x))
        for coord in [x, y]:
            np.testing.assert_allclose(np.diff(coord), .05, atol=1.e-9)
        if key == 'dep':
            assert np.nanmax(z) <= 0
            z = -z
        else:
            assert np.nanmin(z) >= 0
            if key == 'dip':
                assert np.nanmax(z) <= 90
        i, j = (np.rint((a-b[0])/.05).astype(int) for a, b in [(lat, y), (lon, x)])
        take = (i >= 0) & (j >= 0) & (i < len(y)) & (j < len(x))
        field = np.full(lon.shape, np.nan)
        field[take] = z[i[take], j[take]]
        fields.append(field)
    return np.stack(fields, axis=-1)


def contrast(data, w, lat, d, label, use):
    """Standardize to the overlap in area, with a within-band displaced control."""
    band = np.floor(d/25)
    total = np.zeros((3, 3))
    weight = 0.
    for k in np.unique(band[use]):
        j = np.flatnonzero(use & (band == k))
        j = j[np.argsort(lat[j], kind='stable')]
        a = label[j]
        if a.all() or not a.any():
            continue
        b = np.roll(a, len(a)//2)
        def avg(sel):
            return np.average(data[j[sel]], weights=w[j[sel]], axis=0)
        mass = min(w[j[a]].sum(), w[j[~a]].sum())
        total += mass*np.stack([avg(a), avg(~a), avg(b)-avg(~b)])
        weight += mass
    if weight == 0:
        return None
    inside, outside, shift = total/weight
    return np.r_[weight, inside, outside, (inside-outside)[:2], shift[:2]]


def main():
    OUT.mkdir(exist_ok=True)
    g, _, ix, west, _ = regions()
    with np.load(PREVIOUS/'reference.npz') as f, np.load(PREVIOUS/'past.npz') as m:
        np.testing.assert_array_equal(ix, f['ix'])
        np.testing.assert_array_equal(ix, m['ix'])
        bend, _ = predict(*(m[k][:13] for k in ['distance', 'side', 'normal', 'retreat', 'incoming']))
        use = ~west & m['side'][0] & (m['distance'][0] < 600)
        labels = {name: f[name][0, use] for name in NAMES}
        union = np.logical_or.reduce(list(labels.values()))
        print('Mapped nodes total / excluded', sum(f[k][0].sum() for k in NAMES),
              sum(f[k][0, ~use].sum() for k in NAMES))
        d = m['distance'][0, use]
        arms = dict(mapped=union, bend=bend[0, use], arc=m['belt'][0, use])
    assert not (np.sum(list(labels.values()), axis=0) > 1).any()
    ix = ix[use]
    data = surface('sam', g.xyz[ix])
    good = np.isfinite(data).all(axis=1)
    w = g.area[ix]/1.e12
    lat = np.degrees(np.arcsin(g.xyz[ix, 2]))
    np.savez_compressed(OUT/'columns.npz', ix=ix, data=data, w=w, lat=lat, d=d, **labels, **arms)
    print('Profile: area Mkm2, sampled %, depth km, dip deg, uncertainty km')
    for start in range(0, 600, 100):
        for name, mask in [('mapped', union), ('outside', ~union)]:
            a = mask & (d >= start) & (d < start+100)
            b = a & good
            if a.any():
                print(start, name, round(w[a].sum(), 3), round(100*w[b].sum()/w[a].sum(), 1),
                      np.average(data[b], weights=w[b], axis=0).round(1) if b.any() else '-')
    print('Support / in / out / depth & dip contrasts / displaced')
    for lo, hi in [(0, 150), (150, 270), (270, 600)]:
        a = (d >= lo) & (d < hi)
        print(lo, hi, 'mapped area & measured fraction', w[a & union].sum(),
              w[a & union & good].sum()/w[a & union].sum())
        for name, label in arms.items():
            s = contrast(data, w, lat, d, label, good & a)
            print(name, None if s is None else s.round(3))
        if lo == 270:
            for name, label in labels.items():
                for k, l in [('only', label), ('omit', union & ~label)]:
                    s = contrast(data, w, lat, d, l, good & a & (~union | l))
                    print(k, name, (label & a & good).sum(), None if s is None else s.round(3))


if __name__ == '__main__':
    main()
