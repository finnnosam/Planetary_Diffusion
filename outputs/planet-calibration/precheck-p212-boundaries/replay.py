"""Do the extra ownership contacts reach the solver's boundary classification?"""
import json
import numpy as np

from planet_grid.sphere_graph import CubeSphere
from planet_tectonics.params import RIDGE, SUBDUCTION, COLLISION
from scripts import earth_forced
from scripts.earth_windows import digest
from measure import Edges, coords, near, reference, scores, tiny, write
from reference import RUN, MODES, OUT


def run():
    e = Edges(CubeSphere(217))
    result = []
    for mode, age, until in [('physical', 200, 198), ('physical', 40, 38), *((m, 2, 0) for m in MODES)]:
        root = RUN/mode
        hashes = {r['age']: r['hash'] for r in map(json.loads, (root/'response.jsonl').read_text().splitlines())}

        def observe(sim, hosts, state):
            t = int(-sim.t)
            assert hashes[t] == digest(state)
            g = sim.g
            if t == 0:
                target = reference(g, 0)[0]
            else:
                target = earth_forced.load_stage(root/'stages', t, g)[0]
            expect, actual = e.trace(target), e.trace(sim.owner)
            d = near(g, e.mid[actual], e.mid[expect])
            back = near(g, e.mid[expect], e.mid[actual])
            prior = earth_forced.load_stage(root/'stages', t+1, g)[0]
            carried = {p.id: key for key, p in hosts.items()}
            mapped = np.array([carried.get(i, -1) for i in range(sim.owner.max()+1)])[sim.owner]
            assert (mapped >= 0).all()
            row = dict(mode=mode, age=t, area_diff_pct=100*g.area[mapped != target].sum()/g.area.sum(),
                       prior_area_diff_pct=100*g.area[mapped != prior].sum()/g.area.sum(),
                       **scores(e.km[actual], d, 'sim'), **scores(e.km[expect], back, 'ref'))
            active = np.flatnonzero(sim.btype != 0)
            dist = near(g, g.xyz[active], e.mid[expect])
            outside = dist > 250
            if t == 0:
                # Exclude any plausible ambiguity from the age of application or rigid fill.
                with np.load(OUT/'reference/000.npz') as ref, np.load(root/'stages/001.npz') as older:
                    gaps = (ref['owner'] < 0) | (older['owner'] < 0)
                other = e.mid[e.trace(prior)]
                excluded = np.vstack((g.xyz[gaps], other))
                outside[outside] = near(g, g.xyz[active[outside]], excluded) > 250
            for k, mask in [('classified', sim.btype != 0), ('ridge', sim.btype == RIDGE),
                            ('subduction', sim.btype == SUBDUCTION), ('collision', sim.btype == COLLISION),
                            ('trench', sim.trench)]:
                sel = mask[active]
                row[k] = int(sel.sum())
                row[k+'_far'] = int((sel & (dist > 250)).sum())
                row[k+'_interior_today'] = int((sel & outside).sum()) if t == 0 else None
            if t in (199, 198, 39, 38):
                with np.load(root/f'stages/{t:03}.npz') as z:
                    assert not len(z['missing'])
                    fill = z['owner'] < 0
                mark = tiny(sim.owner, g.nbr)[0]
                np.savez_compressed(OUT/f'edges/{t:03}.npz', ref=expect, fill=fill,
                                    direct=~(fill[e.i[expect]] | fill[e.j[expect]]), physical=actual,
                                    physical_sim=d, physical_ref=back, physical_tiny=mark[e.i[actual]] | mark[e.j[actual]])
            if mode == 'physical':
                x, y = coords(e.mid[actual]).T
                region = ((x >= 10) & (x < 120) & (y < -35) & (y >= -75)) if t >= 198 else (
                    ((x >= 165) | (x < -150)) & (y > 5) & (y < 32))
                pair = np.sort(np.column_stack((mapped[e.i[actual]], mapped[e.j[actual]])), axis=1)
                sel = region & (d > 250)
                ids, inv = np.unique(pair[sel], axis=0, return_inverse=True)
                totals = np.bincount(inv, weights=e.km[actual[sel]])
                print('Far km by pair', [(ids[i].tolist(), round(totals[i])) for i in totals.argsort()[::-1][:4]])
            result.append(row)
            print(mode, t, *(round(row[k], 1) for k in ('area_diff_pct', 'prior_area_diff_pct', 'ref_within100',
                                                          'sim_within100', 'classified', 'classified_far', 'trench_far')))
        earth_forced.verify(root, 'forced', age, until, observe=observe)
    write('replays.csv', result)


if __name__ == '__main__':
    run()
