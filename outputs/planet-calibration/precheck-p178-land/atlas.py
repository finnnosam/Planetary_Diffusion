"""Build an offline atlas from the same weighted readings as the history tables."""
import base64
import json
import numpy as np
from planet_grid.sphere_graph import CubeSphere
from planet_reviews.atlas_terrain import grid
from scripts.earth_history import COLORS, LINK, code, equirect_nodes, read_earth, reduce_grid
from history import DATES, OUT, inputs
from shore import reading, regions


def pack(a):
    a = a.ravel().astype(np.uint8)
    assert a.size == 180*360 and a.max() < 16
    return base64.b64encode((a[::2]*16+a[1::2]).tobytes()).decode('ascii')


def build():
    history = json.loads((OUT/'history.json').read_text())
    g = CubeSphere(217)
    idx = equirect_nodes(g, 720)
    atlas = grid(180)
    for age in DATES:
        c, _, z = inputs(g, idx, age)
        raw = read_earth(age).astype(float).ravel()
        row = history[str(age)]
        zones = regions(g, c)
        row['zone'] = pack(np.argmax([reduce_grid(zones[k][idx], 4)
                                      for k in ('interior','margin','ocean')], axis=0))
        for kind in ('raw','marine'):
            d = row[kind]
            ref = reading(raw, atlas, kind == 'marine')
            for name, entry in d.items():
                v = ref if name == 'reference' else reading(z.ravel()-entry['shift_m'], atlas, kind == 'marine')
                bands = code(v)
                np.testing.assert_array_equal(bands >= 4, v > 0)
                np.testing.assert_allclose(100*np.average(bands >= 4, weights=atlas.area), entry['land'])
                entry['pixels'] = pack(bands)
    data = dict(ages=DATES, history=history, colors=COLORS)
    from viewer import PAGE
    (OUT/'index.html').write_text(PAGE.replace('@@DATA@@', json.dumps(data, allow_nan=False, separators=(',', ':')))
                                 .replace('@@LINK@@', LINK), encoding='utf-8')


if __name__ == '__main__':
    build()
