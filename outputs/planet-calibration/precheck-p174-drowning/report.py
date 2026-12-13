"""Compare the two prescribed 250 Myr mantle histories with the standard Earth atlas."""
import json

import numpy as np

from long import LONG, PAIR
from scripts.earth_history import AGES, CubeSphere, equirect_nodes, read_earth, reduce_grid, statistics
from scripts.earth_motion import (compare_errors, coverage, integrity, submerged, terrain_scores,
                                  write_report)


def score(rows):
    result = compare_errors(rows, first=200, names=PAIR)
    main = {'land_pct', 'median_m'}
    result['improved'] = (all(result['slabs'][k] <= .8*result['inherited'][k] for k in main)
                          and len(set(result['lower'])-main) >= 2)
    return result


def report():
    graph = CubeSphere(217)
    index = equirect_nodes(graph, 720)
    a = graph.area
    x, y, z = graph.xyz.T
    lat, lon = np.degrees(np.arcsin(z)), np.degrees(np.arctan2(y, x))
    box = (lat > -30) & (lat < -20) & (lon > 120) & (lon < 145)
    maps = [np.stack([read_earth(t) for t in AGES])]
    checks, approximation, region = {}, {}, {}
    fractions = {t: [] for t in AGES}
    highlights = [[] for t in AGES]
    for kind in PAIR:
        folder = LONG/kind
        rows = [json.loads(r) for r in (folder/'history.jsonl').read_text().splitlines()]
        checks[kind] = integrity(rows)
        approximation[kind] = coverage(rows)
        seq = []
        for i, t in enumerate(AGES):
            path = folder/f'{t:03}.npz'
            with np.load(path) as d:
                h = d['elevation_m']
                if d['time_myr'] != -t or not np.isfinite(h).all():
                    raise ValueError(f'Invalid {kind} map at {t}')
                seq.append(reduce_grid(h[index], 4))
                if t == 0:
                    region[kind] = dict(continental_pct=100*np.average(d['continental'][box], weights=a[box]),
                                        submerged_pct=100*np.average(h[box] <= 0, weights=a[box]),
                                        height_m=float(np.median(h[box])))
            mask, pct = submerged(path, index, a)
            np.testing.assert_allclose(pct, rows[250-t]['wet_pct'])
            highlights[i].append(mask)
            fractions[t].append(pct)
        maps.append(np.stack(seq))
    terrain, scores = terrain_scores(maps, score)
    result = dict(labels=['Reconstructed Earth', 'Slabs + background', 'Slabs only'], inherited_slabs=True,
                  integrity=checks, coverage=approximation, terrain=terrain, scores=scores, australia=region,
                  submerged_pct_continent=fractions, turnover=[statistics(z) for z in maps])
    write_report(LONG/'comparison', result, maps, highlights, support=True)


if __name__ == '__main__':
    report()
