"""Count receivers available with and without competition and internal grid boundaries."""
import json
from unittest.mock import patch

import numpy as np
from planet_tectonics.composition import nearest_label, collision_kernel
from paired import OUT, DATA, ROOT, original_return, resume
from scripts import earth_forced as driver


def measure(s, keys, k, site, volume, out):
    g = s.g
    w, _, _ = s._tent[k]
    readers = w[(s._claim_idx[k, w] == site) & (out[w] > 0)]
    recv = s.world['cont'] | (volume > 0)
    nb = np.maximum(g.nbr, 0)
    valid = (g.nbr >= 0) & recv[:, None] & recv[nb]
    motion = np.full(max(keys)+1, -1)
    for pid, key in keys.items():
        motion[pid] = key
    assert (motion[s.owner] >= 0).all()

    def assigned(owner, src):
        edge = valid & (owner[:, None] == owner[nb])
        lab, d = nearest_label(np.where(src, np.arange(g.size), -1).astype(np.int64),
                               g.nbr, np.where(edge, g.dist, 1e30))
        return lab, g.area*collision_kernel(d)

    lab, wt = assigned(s.owner, volume > 0)
    for source in np.unique(lab[readers]):
        assert volume[source] > 0
        print('source', source, 'km³', round(volume[source]/1e9), 'readers', readers[lab[readers] == source])
        # Identify buried continental columns at the source. Verify against
        # actual delivery before attributing the deposit to these columns.
        total = 0.
        for p in s.plates:
            ids = np.flatnonzero(p.mask & p.cont & (p.under > s.p['hidden_steps']))
            if not ids.size:
                continue
            for j in ids[s._forward_nodes(p)[ids] == source]:
                v = g.area[j]*(float(p.thick[j])+float(p.sed[j])*s.p['continental_sediment'])
                total += v
                print('candidate', p.id, keys[p.id], j, int(p.under[j]), round(v/1e9), p.id in s.remnants)
        print('continental candidates / delivery', total/volume[source])
        for name, owner in [('grid', s.owner), ('rotation', motion[s.owner]), ('all', np.zeros_like(s.owner))]:
            for competition in (True, False):
                label, weight = assigned(owner, volume > 0 if competition else np.arange(g.size) == source)
                cells = (label == source) & (weight > 0)
                if name == 'grid' and competition:
                    np.testing.assert_allclose(out[cells].sum(), volume[source], rtol=1e-10)
                print(name, 'competing' if competition else 'alone', cells.sum(),
                      'area km²', round(g.area[cells].sum()/1e6),
                      'effective km²', round(weight[cells].sum()/wt[source]*g.area[source]/1e6))


@original_return()
def probe(row):
    age = row['age']
    pid, site, *_ = row['sources'][0]
    if age == 127:
        s, hosts = resume(130)
        s.separate_grids = s.follow_material = True
    else:
        s, hosts = driver.resume(ROOT/'warm', 125, (DATA/'separate-130').resolve())
    hosts, _ = driver.drive(s, hosts, ROOT/'stages', age+3)
    keys = {}
    transfer = driver.transfer
    spread = s._spread_collision

    def lookup(*args):
        h, info = transfer(*args)
        keys.update({p.id: key for key, p in h.items()})
        keys.update(s.remnants)
        return h, info

    def inspect(volume):
        out = spread(volume)
        k = next(i for i, p in enumerate(s.plates) if p.id == pid)
        print(age, 'Ma', 'grid', pid, 'reconstruction', keys[pid])
        measure(s, keys, k, site, volume, out)
        return out

    with patch.object(driver, 'transfer', lookup), patch.object(s, '_spread_collision', inspect):
        driver.drive(s, hosts, ROOT/'stages', age+2)


if __name__ == '__main__':
    for item in json.loads((OUT/'collision.json').read_text()):
        if item['case'] == 'original':
            probe(item)
