"""Try direct host assignment on the original retirement grid before welding."""
from pathlib import Path
from unittest.mock import patch
import json
import sys

import numpy as np

from planet_grid.fields import nearest_nodes
from planet_tectonics.graphops import components, nearest_label
from scripts import earth_forced as d

CASES = [(130, 128), (85, 83), (51, 50)]
ORDINARY = d.transfer


def plan(sim, hosts, labels, vectors):
    plates = {p.id: p for p in sim.plates}
    host = {k: p for k, p in hosts.items() if k in vectors and p.id in plates}
    created = sorted(set(vectors)-host.keys())
    for k in created:
        pick = labels == k
        parent = np.bincount(sim.owner[pick], weights=sim.g.area[pick]).argmax()
        host[k] = sim._new_plate([0., 0., 1.], 0.)
        host[k].Q = plates[parent].Q.copy()
    retired, todo = [], []
    for key, src in hosts.items():
        if key in vectors or src.id not in plates:
            continue
        into = d._successor(sim, src, labels)
        dst = host[into]
        if not dst.mask.any():
            sim.plates.remove(dst)
            host[into] = src
        else:
            todo.append((src, dst))
        retired.append([int(key), into])
    return host, created, retired, todo


def geometry(sim, small, k, j, shares, labels):
    g = sim.g
    pull = np.bincount(j, weights=g.area[k], minlength=g.size)
    w = sim._forward_nodes(small)
    source = small.mask & small.cont & ((pull > 0) | (sim.owner[w] == small.id))
    read = (pull > 0) & source
    if not read.any():
        return
    peak = int(shares['thick'].argmax())
    label = components(source, g.nbr)
    region = label == label[peak]
    near, _ = nearest_label(np.where(read, np.arange(g.size), -1), g.nbr, g.dist)
    ids = np.flatnonzero(source & (near == peak))
    print('peak group', small.id, 'sites', int(np.isin(j, np.flatnonzero(region)).sum()),
          'component', int(region.sum()), 'peak donors', ids.tolist(), 'input m', small.thick[ids].tolist(),
          'assigned IDs', labels[w[ids]].tolist(), 'under', small.under[ids].tolist(),
          'area ratio', g.area[ids].sum()/pull[peak], 'output m', shares['thick'][peak])


def direct(sim, hosts, labels, vectors, mode, row):
    if mode == 'original':
        return ORDINARY(sim, hosts, labels, vectors)
    g = sim.g
    v, s = sim.continental_volume(), sim.continental_sediment_volume()
    host, created, retired, todo = plan(sim, hosts, labels, vectors)
    keys = np.array(sorted(host))
    target = np.array([host[k].id for k in keys])[np.searchsorted(keys, labels)]
    byid = {p.id: p for p in sim.plates}
    area = 0.
    for src, main in todo:
        w = sim._forward_nodes(src)
        ok = src.mask & (src.under == 0) & (sim.owner[w] == src.id)
        if mode == 'other':
            ok &= target[w] != main.id
        sites = np.flatnonzero(ok)
        start = src.mask.copy()
        for pid in np.unique(target[w[sites]]):
            ids = sites[target[w[sites]] == pid]
            dst = byid[pid]
            area += d.change_host(g, src, dst, ids, target, sim._forward_nodes(dst))
        moved = start & ~src.mask
        if moved.any():
            # Only release territory vacated by a moved site. Keep any
            # world point still holding a cell on the retiring plate.
            owned = np.flatnonzero(sim.owner == src.id)
            release = np.zeros(g.size, bool)
            release[owned] = moved[nearest_nodes(g, g.xyz[owned]@src.Q)]
            release[w[moved]] = True
            release[w[src.mask]] = False
            release &= sim.owner == src.id
            sim.owner[release] = target[release]
        row['moves'].append([src.id, main.id, len(sites), int(moved.sum())])
    row['direct_km2'] = area/1e6
    row['direct_crust'] = abs(sim.continental_volume()/v-1)
    row['direct_sed'] = abs(sim.continental_sediment_volume()/s-1)
    for src, dst in todo:
        if src.mask.any():
            sim.merge(dst, src)
        else:
            sim.plates.remove(src)
            old = sim.owner == src.id
            sim.owner[old] = target[old]
    result, stats = ORDINARY(sim, host, labels, vectors)
    assert not stats['created'] and not stats['retired']
    stats.update(created=created, retired=retired, transfer_km2=stats['transfer_km2']+area/1e6,
                 crust_delta_km3=(sim.continental_volume()-v)/1e9,
                 sediment_delta_km3=(sim.continental_sediment_volume()-s)/1e9)
    return result, stats


def path(root, folder, age, stop, mode):
    series = []
    drive = d.drive

    def trace(sim, hosts, stage, t):
        erode, allocate, merge = sim._erode, sim._merge_shares, sim.merge
        row = dict(mode=mode, arrival=t-1, moves=[])
        series.append(row)
        v, s = sim.continental_volume(), sim.continental_sediment_volume()

        def maximum():
            return max(float(p.thick[p.mask].max(initial=0.)) for p in sim.plates)

        row['material'] = maximum()

        def welded(big, small):
            merge(big, small)
            row['material'] = max(row['material'], maximum())

        def before(sim, hosts, labels, vectors):
            def shares(small, k, j, free, big):
                a, live = allocate(small, k, j, free, big)
                if (t, small.id) in [(51, 89), (84, 66), (130, 0)]:
                    geometry(sim, small, k, j, a, labels)
                return a, live
            with patch.object(sim, '_merge_shares', shares):
                result = direct(sim, hosts, labels, vectors, mode, row)
                row['material'] = max(row['material'], maximum())
                return result

        def surface(th):
            cut, deposit = erode(th)
            z = sim.z_last
            area = sim.g.area
            row.update(high=float(z.max()), node=int(z.argmax()), cut=float(-cut.min()),
                       eroded=float(-np.minimum(cut, 0.)@area/1.e9),
                       excess=float(np.maximum(z-8850., 0.)@area/1.e9))
            return cut, deposit

        with patch.object(d, 'transfer', before), patch.object(sim, '_erode', surface), \
                patch.object(sim, 'merge', welded):
            new, info = drive(sim, hosts, stage, t)
        row['material'] = max(row['material'], maximum())
        st = sim.state()
        row.update(peak=float(st['elevation_m'].max()), minimum=float(st['crust_thickness_m'].min()),
                   crust=abs(info['crust_delta_km3']*1.e9/v), sediment=abs(info['sediment_delta_km3']*1.e9/s),
                   mismatch=info['mismatch_pct'], moved=info['transfer_km2'])
        print(mode, row, flush=True)
        return new, info

    if mode == 'original':
        with patch.object(d, 'drive', trace):
            d.verify(root, folder, age, stop)
    else:
        sim, hosts = d.resume(root, age, folder)
        for t in range(age, stop, -1):
            hosts, _ = trace(sim, hosts, root/'stages', t)
    return series


def measure(root, folder, cases, modes, name):
    out = Path(__file__).with_name(name+'.json')
    data = {}
    for age, stop in cases:
        for mode in modes:
            data.setdefault(mode, []).append(path(root, folder, age, stop, mode))
            out.write_text(json.dumps(data, allow_nan=False))


if __name__ == '__main__':
    longer = '--long' in sys.argv
    cases = [(a, a-10) for a, _ in CASES] if longer else CASES
    modes = ['original', 'other'] if longer else ['original', 'other', 'all']
    measure(Path(sys.argv[1]), sys.argv[2], cases, modes, sys.argv[3])
