"""Map the existing connected-lowland measure on native cells. Run after maps.py linear exact [reserve]."""
from pathlib import Path
import sys

import numpy as np
from PIL import Image, ImageColor

from planet_earth.reference import ice_mask
from planet_grid.paths import OUTPUTS
from planet_grid.sphere_graph import CubeSphere
from planet_reviews.geography import marine_surface
from planet_tectonics.graphops import components
from scripts.earth_drift import snapshot

from maps import ARMS, DATES, OUT, SEEDS, VIEWS, load, view, write

LEGEND = [('Water', '#193c55'), ('Land ≥ 200 m', '#b2af9e'), ('Other lowland', '#3bc1ad'),
          ('Largest lowland', '#ffb62f'), ('Ice mask', '#eef3f3')]
COLORS = np.array([ImageColor.getrgb(hexcode) for _, hexcode in LEGEND], np.uint8)
LATE = list(range(40, -1, -5))


def classify(g, z, valid):
    """Measure components on the sphere, including connections across the map edge."""
    assert np.isfinite(z).all()
    land = valid & (z > 0.)
    low = land & (z < 200.)
    regions = components(low, g.nbr)
    area = np.bincount(regions[low], weights=g.area[low])
    labels = np.zeros(g.size, np.uint8)
    labels[land] = 1
    labels[low] = 2
    if area.size:
        labels[low & (regions == area.argmax())] = 3
    labels[~valid] = 4
    total = g.area[land].sum()
    largest = g.area[labels == 3].sum()/1.e12
    np.testing.assert_allclose(largest, area.max(initial=0.)/1.e12)
    return labels, [100.*g.area[low].sum()/total if total else 0., largest]


def emit(pixels, labels, stem):
    mask, native, _ = pixels
    result = np.zeros((*mask.shape, 4), dtype=np.uint8)
    result[mask, :3] = COLORS[labels[native]]
    result[mask, 3] = 255
    name = 'maps/low-'+stem+'.png'
    Image.fromarray(result).save(OUT/name, compress_level=3)
    return name


def checked(values, review):
    np.testing.assert_allclose(values, [review['low200'], review['largest_low']], atol=1.e-10, rtol=1.e-10)


def build(g, pixels, key):
    earth = key == 'modern'
    arm = ARMS['exact' if earth else key]
    review = load(arm.parent/'reviews/geography.json')
    frames = load(OUT/(key+'.json'))
    valid = ~ice_mask(g) if earth else np.ones(g.size, bool)
    results = {}
    for seed in ([0] if earth else SEEDS):
        ages = [0] if earth else sorted(set(DATES+LATE), reverse=True)
        late = {k: [] for k in VIEWS}
        for age in ages:
            src = OUTPUTS/'planet-reference/earth-n217.npz' if earth else snapshot(arm, seed, age)
            with np.load(src) as values:
                if not earth:
                    assert values['time_myr'] == -age
                z = values['elevation_m'].astype(float)
            for kind, surface in zip(VIEWS, (z, marine_surface(z, g)[0]), strict=True):
                labels, measures = classify(g, surface, valid)
                if age in LATE:
                    late[kind].append(measures)
                if age not in DATES:
                    continue
                frame = frames[kind] if earth else frames[str(seed)][str(age)][kind]
                stem = Path(frame['src']).stem
                land = 100.*g.area[valid & (surface > 0.)].sum()/g.area[valid].sum()
                np.testing.assert_allclose(land, frame['land'], atol=1.e-9)
                record = dict(src=emit(pixels, labels, stem), low_pct=measures[0], largest=measures[1])
                assert frame['src'] not in results
                results[frame['src']] = record
                if age == 0:
                    suffix = '' if kind == 'raw' else '_marine'
                    if earth:
                        checked(measures, review['earth'+suffix])
                    else:
                        ref = review[arm.name][f'seed{seed}']
                        assert len(late[kind]) == ref['n_window'] == 9
                        checked(measures, ref['end'+suffix])
                        mean = np.mean(late[kind], axis=0)
                        checked(mean, ref['window'+suffix])
                        record['mean'] = mean[1]
        print('checked', key, seed, 'present and late' if seed else 'Earth', flush=True)
    write(OUT/('low-'+key+'.json'), results)


if __name__ == '__main__':
    globe = CubeSphere(217)
    projection = view(globe)
    for rule in sys.argv[1:]:
        if rule not in ARMS:
            raise ValueError(rule)
        build(globe, projection, rule)
        if rule == 'exact':
            build(globe, projection, 'modern')
