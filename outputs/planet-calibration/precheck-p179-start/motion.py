"""Free and prescribed first ten Myr with water accounting at each step."""
from concurrent.futures import ProcessPoolExecutor
import json
import numpy as np

from scripts.earth_replay import prescribe, restored, rotations
from starts import OUT, BASE, check, equirect_nodes, reduce_grid


def run(pair):
    name, mode = pair
    folder = OUT/name
    forced = mode == 'prescribed'
    s, meta = restored(folder, None, forced)
    idx = equirect_nodes(s.g, 720)
    if forced:
        stages = rotations(meta['initial_ids'])
    maps, rows = [], []
    for i in range(11):
        if i:
            if forced:
                expected = prescribe(s, stages[i-1])
            s.step()
            if forced:
                assert not s.events
                np.testing.assert_allclose([pl.Q for pl in s.plates], expected, atol=1e-8, rtol=0)
        st = s.state()
        rows.append(check(s, st))
        z = st['elevation_m']
        if i == 0:
            np.testing.assert_array_equal(z, np.load(folder/'z.npy'))
        if forced and name == 'control' and i in (0, 10):
            old = np.load(BASE/'forced'/f'{250-i}.npz')['elevation_m']
            print('control check', i, abs(z-old).max())
        maps.append(reduce_grid(z[idx], 4))
        print(name, mode, i, rows[-1]['peak'], rows[-1]['minimum'], flush=True)
    np.save(folder/f'{mode}.npy', maps)
    (folder/f'{mode}.json').write_text(json.dumps(rows, indent=2, allow_nan=False))


if __name__ == '__main__':
    with ProcessPoolExecutor(4) as pool:
        list(pool.map(run, [(name, mode) for name in ('control', 'exchange', 'margin') for mode in ('free', 'prescribed')
                            if not (OUT/name/f'{mode}.json').exists()]))
