"""Trace the modern categorical reader backwards through real host moves.

The world thickness is an overlap average. Never invert it as if a
single plate column held all of the observed mass.
"""
import argparse

import numpy as np

from planet_grid.fields import nearest_nodes
from planet_landscape.graph_landscape import priority_flood
from scripts.earth_event_atlas import boxes, coords, low, main_water, references, save
from scripts.earth_event_replay import OUT, ROOT, SEGMENTS, forced
from scripts.earth_drift import AGES
from scripts.earth_history import read_earth


def history(age):
    for start, end in SEGMENTS+[(250, 240)]:
        if end <= age < start or age == start == 250:
            return OUT/str(start)/f'{age:03}.npz'
    raise ValueError(age)


def find(keys, query):
    if (np.diff(keys) <= 0).any():
        raise ValueError('Unsorted material')
    i = np.searchsorted(keys, query).clip(max=len(keys)-1)
    return i, keys[i] == query


def previous(key, moves):
    if not moves.size:
        return key.copy()
    src, dst = moves
    order = dst.argsort()
    i, match = find(dst[order], key)
    return np.where(match, src[order[i]], key)


def paths(g, limit):
    ref = references(g)
    masks = boxes(*coords(g.xyz))
    sel = np.logical_or.reduce(list(masks.values())) & (ref > 0)
    modern = np.flatnonzero(sel)
    records = []
    for t in range(limit+1):
        with np.load(history(t)) as d:
            if t == 0:
                key = d['plate_id'][modern]*g.size+d['reader'][modern]
                key[d['new_crust'][modern]] = -1
            i, live = find(d['out_key'], key)
            key[~live] = -1
            slot = np.searchsorted(d['ids'], key//g.size)
            w = modern.copy()
            if t:
                w[live] = nearest_nodes(g, np.einsum('ijk,ik->ij', d['Q'][slot[live]], g.xyz[key[live] % g.size]))
            host = np.where(live, d['host'][slot], -1)
            old = previous(key, d['moves']) if t < 250 else key
            r = dict(world=w, key=key.copy(), host=host, moved=key != old, live=live,
                     hidden=live & (d['out_under'][i] > 0), same=live & (d['plate_id'][w] == key//g.size))
            for k in ['crust', 'sed', 'cont']:
                r[k] = np.where(live, d['out_'+k][i], 0)
            if t < 250:
                j, found = find(d['in_key'], key)
                for k in ['crust', 'sed']:
                    r['in_'+k] = np.where(found, d['in_'+k][j], 0.)
                old[~found] = -1
            records.append(r)
            key = old
    np.savez(OUT/'paths.npz', modern=modern, **{k: np.stack([r[k] for r in records if k in r]) for k in records[0]})


def surfaces(g, d):
    z = d['elevation_m'].astype(float)
    spill = priority_flood(z, z < -1500., np.zeros(g.size, bool), g.nbr, 0.)
    return z, spill


def readings(g, d, m, t):
    z, spill = surfaces(g, d)
    sea = float(d['sea_level_m'])
    thick = d['crust_thickness_m'].astype(float)
    dyn, thermal = d['dynamic_topography_m'], d['thermal']
    # Separate local wet basement, positive crust load and bulk cover
    # from the exact combined dry and wet deflection on continents.
    load = float(d['load'])
    base = 300.+np.minimum(thick-38000., 0.)*470./3300.
    base += np.minimum(base-load, 0.)*1030./2270.
    top = np.maximum(thick-38000., 0.)+d['sediment_bulk_m']
    random = m._knots_at(m.unplaced, -t)
    if t > 210:
        a = (250-t)/40
        a = .5*np.pi*a*a*(3-2*a)
        random = np.cos(a)*m._measured_at(-t)+np.sin(a)*random
    fields = dict(z=z, bed=z+sea, sill=spill, crust=thick, solid=d['sediment_m'], bulk=d['sediment_bulk_m'],
                  base=base, excess=np.maximum(thick-38000., 0.), bend=z+sea-thermal-dyn-base-top,
                  thermal=thermal, mantle=dyn, air=d['dynamic_topography_air_m'], random=random,
                  raw=z <= 0, marine=spill <= 0, main=main_water(z, g), low=low(z), continent=d['continental'],
                  highland=z > 500, new=d['new_crust'])
    if 'before' in d:
        for k in ['before', 'gather', 'deformed', 'rift', 'cut', 'deposit', 'incoming']:
            fields[k] = d[k]
        fields.update(gain=np.maximum(d['deposit'], 0.), removal=np.minimum(d['deposit'], 0.),
                      deformation=d['deformed']-d['gather'], prebed=d['before']+float(d['before_sea']))
        fields['stack'] = np.where(d['new_crust'], 0., d['tectonic_thickening_m']-fields['deformation'])
    return fields


def timeline(sim, limit):
    g = sim.g
    with np.load(OUT/'paths.npz') as data:
        p = dict(data)
    modern = p['modern']
    a = g.area[modern]/1e12
    ref = references(g)[modern]
    masks = boxes(*coords(g.xyz[modern]))
    rows = []
    for t in range(limit+1):
        with np.load(history(t)) as d:
            f = readings(g, d, sim.mantle, t)
            sea = float(d['sea_level_m'])
            presea = float(d['before_sea']) if t < 250 else np.nan
        w = p['world'][t]
        live = p['live'][t]
        if t in AGES:
            x, y = coords(g.xyz[w])
            historic = read_earth(t)[(90-y).astype(int).clip(0, 179), (180+x).astype(int) % 360]
        for name, box in masks.items():
            for group, mask in [('low', box & low(ref)), ('high', box & (ref > 200))]:
                q = mask & live
                area = a[q].sum()
                if not area:
                    continue

                def mean(arr):
                    return np.sum(a[q]*arr[q])/area

                row = dict(age=t, region=name, group=group, area=area, sea=sea, presea=presea,
                           fixed_raw=np.sum(a[mask]*f['raw'][modern[mask]]),
                           fixed_marine=np.sum(a[mask]*f['marine'][modern[mask]]),
                           ref_wet=mean(historic <= 0) if t in AGES else np.nan,
                           ref_z=mean(historic) if t in AGES else np.nan,
                           host=np.bincount(p['host'][t, q], weights=a[q]).argmax())
                for k in ('hidden', 'same', 'moved', 'crust', 'sed', 'cont', 'in_crust', 'in_sed'):
                    row['plate_'+k] = mean(p[k][t]) if t < len(p[k]) else np.nan
                row.update({k: mean(v[w]) for k, v in f.items()})
                rows.append(row)
    save(OUT/'timeline.csv', rows)


if __name__ == '__main__':
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--limit', type=int, default=250)
    args = parser.parse_args()
    sim, _ = forced._restore_driver(ROOT)
    paths(sim.g, args.limit)
    timeline(sim, args.limit)
