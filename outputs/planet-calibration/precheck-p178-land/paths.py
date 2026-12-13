"""Follow 80 Ma positions using prescribed stage rotations. No terrain assimilation."""
import numpy as np
from planet_grid.fields import nearest_nodes, rotation
from planet_grid.sphere_graph import CubeSphere
from scripts.earth_forced import load_stage
from recover import ROOT, OUT, AGES


def paths(g):
    pts = g.xyz.copy()
    track = [np.arange(g.size)]
    approximate = np.zeros(g.size, int)
    for age in range(80, 0, -1):
        where = nearest_nodes(g, pts)
        labels, vectors, _ = load_stage(ROOT/'stages', age, g)
        with np.load(ROOT/'stages'/f'{age:03}.npz') as data:
            raw = data['owner'][where]
            approximate += (raw < 0) | np.isin(raw, data['missing'])
        ids = labels[where]
        for key, vector in vectors.items():
            angle = np.linalg.norm(vector)
            if angle:
                hit = ids == key
                pts[hit] = pts[hit]@rotation(vector/angle, angle).T
        if age-1 in AGES:
            np.testing.assert_allclose(np.linalg.norm(pts, axis=1), 1., rtol=0., atol=1e-10)
            track.append(nearest_nodes(g, pts))
            print('Matched positions at', age-1, 'Ma', flush=True)
    assert len(track) == len(AGES)
    return np.array(track), approximate


if __name__ == '__main__':
    track, approximate = paths(CubeSphere(217))
    np.savez_compressed(OUT/'paths.npz', track=track, approximate=approximate)
