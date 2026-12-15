"""Measure contact kinematics on the two plate sides, plus relief and material budgets."""
import argparse

import numpy as np

from planet_grid.fields import equirect_nodes, nearest_nodes, rotation
from planet_grid.sphere_graph import CubeSphere
from planet_reviews.atlas_terrain import grid, reduce_grid
from planet_reviews.geography import marine_surface
from planet_tectonics.boundaries import boundary_frame_ring
from scripts.earth_drift import AGES, snapshot
from scripts.earth_event_atlas import coords, save
from scripts.earth_event_paths import history
from scripts.earth_event_replay import OUT, ROOT
from scripts.earth_history import read_earth

LONGITUDES = (77, 85, 92)


def velocities(g, d, age, *, root=ROOT):
    """Use both local plate velocities, sampling the reference back at the departure sites."""
    with np.load(root/f'stages/{age+1:03}.npz') as ref:
        ids, om = ref['ids'], ref['omega']
        owner, net, vel = ref['owner'], ref['network'], ref['velocity']
    table = np.full((g.size, 3), np.nan)
    rigid = np.isin(owner, ids)
    table[rigid] = np.cross(om[np.searchsorted(ids, owner[rigid])], g.xyz[rigid])*g.radius/1e3
    table[net] = vel
    omega = om[np.searchsorted(ids, d['host'])]
    slot = np.full(d['ids'].max()+1, -1, dtype=int)
    slot[d['ids']] = np.arange(len(d['ids']))
    plate = d['plate_id'].astype(int)
    other, normal = boundary_frame_ring(plate, slot, omega/1e6, g.xyz, g.nbr, g.radius)
    x, y = coords(g.xyz)
    mask = (other >= 0) & (x >= 75) & (x < 94) & (y >= 5) & (y < 40) & d['continental']
    i = np.flatnonzero(mask)
    # Choose the nearest continental neighbour on the selected opposing plate.
    nb = g.nbr[i]
    ok = (nb >= 0) & (plate[nb] == other[i, None]) & d['continental'][nb]
    j = nb[np.arange(len(i)), np.argmin(np.where(ok, g.dist[i], np.inf), axis=1)]
    i, j = i[ok.any(1)], j[ok.any(1)]
    left, right = slot[plate[i]], slot[plate[j]]
    n = normal[i]
    applied = np.sum(np.cross(omega[left]-omega[right], g.xyz[i])*n, axis=1)*g.radius/1e3
    # Stored convergence is thresholded by classification. Compare its active entries.
    recorded = d['convergence_mm_yr'][i]
    active = recorded != 0
    np.testing.assert_allclose(applied[active], recorded[active], atol=.0001, rtol=0)

    def depart(k):
        w = slot[plate[k]]
        prev = np.empty_like(k)
        for u in np.unique(w):
            v = omega[u]
            a = np.linalg.norm(v)
            sel = w == u
            prev[sel] = nearest_nodes(g, g.xyz[k[sel]]@rotation(v/a, a)) if a else k[sel]
        return prev

    u, v = depart(i), depart(j)
    wanted = np.sum((table[u]-table[v])*n, axis=1)
    actual = np.sum((np.cross(omega[left], g.xyz[i])-np.cross(omega[right], g.xyz[j]))*n, axis=1)*g.radius/1e3
    north = n[:, 2]/np.cos(np.radians(y[i]))
    region = (x >= 75) & (x < 94) & (y >= 10) & (y < 40)
    side = np.flatnonzero(region)
    n0 = np.radians(y[side])
    l0 = np.radians(x[side])
    unit = np.column_stack([-np.sin(n0)*np.cos(l0), -np.sin(n0)*np.sin(l0), np.cos(n0)])
    applied_n = np.cross(omega[slot[plate[side]]], g.xyz[side])*g.radius/1e3
    broad = (side, x[side], y[side], (applied_n*unit).sum(1), (table[depart(side)]*unit).sum(1))
    return dict(i=i, j=j, lat=y[i], lon=x[i], north=north, source=d['host'][left], target=d['host'][right], broad=broad,
                normal=applied, actual=actual, reference=wanted, network=np.isin(u, net) | np.isin(v, net),
                mismatch=(rigid[u] & (owner[u] != d['host'][left])) | (rigid[v] & (owner[v] != d['host'][right])))


def contact(g, v, lon):
    section = (v['lon'] >= lon-2) & (v['lon'] < lon+2)
    pair = section & np.isin(v['source'], [501, 801]) & (v['target'] == 301)
    valid = pair & np.isfinite(v['reference'])
    a = np.sqrt(g.area[v['i']])/1e3
    result = dict(edges=int(section.sum()), pairs=int(pair.sum()), matched=int(valid.sum()),
                  km=.796*a[pair].sum())
    for pid in (501, 801):
        m = valid & (v['source'] == pid)
        result[f'contacts_{pid}'] = int(m.sum())
        for k in ['actual', 'reference']:
            result[f'{k}_{pid}'] = np.average(v[k][m], weights=a[m]) if m.any() else np.nan
    for key in ['lat', 'north', 'normal', 'actual', 'reference', 'network', 'mismatch']:
        result[key] = np.average(v[key][valid], weights=a[valid]) if valid.any() else np.nan
    for key in ['actual', 'reference']:
        result[key+'_closing'] = np.average(v[key][valid].clip(min=0), weights=a[valid]) if valid.any() else np.nan
    side, x, y, sim, ref = v['broad']
    zone = (x >= lon-2) & (x < lon+2) & np.isfinite(ref)
    for name, speeds in [('applied', sim), ('recon', ref)]:
        def speed(s, n):
            m = zone & (y >= s) & (y < n)
            return np.average(speeds[m], weights=g.area[side[m]]) if m.any() else np.nan

        result[name+'_wide'] = speed(10, 13)-speed(37, 40)
        result[name+'_belt'] = speed(24, 27)-speed(34, 37)
    return result


def budget(g, x, y, d, lon, flow):
    # Integrals in km³ over a fixed geographic section, not a closed material parcel.
    q = (x >= lon-2) & (x < lon+2) & (y >= 5) & (y < 40) & d['continental']
    a = g.area/1e9
    def volume(z):
        return a[q]@z[q].astype(float)
    # New rift sites replace the gathered ocean column before the
    # tectonic ledger starts. Attribute only pre-existing columns.
    c = d['tectonic_thickening_m']-(d['deformed']-d['gather'])
    if c[~d['new_crust']].min() < -.05:
        raise ValueError('Negative collision residual')
    c = np.where(d['new_crust'], 0., c)
    p = d['plate_id']
    moved = d['moves'][1]
    slot = np.searchsorted(d['ids'], moved//g.size)
    present = np.isin(moved//g.size, d['ids'])
    slot, moved = slot[present], moved[present]
    pos = np.einsum('ijk,ik->ij', d['Q'][slot], g.xyz[moved % g.size])
    sites = nearest_nodes(g, pos)
    w = (x >= lon-2) & (x < lon+2) & (y >= 26) & (y < 36)
    top = w & d['continental']
    pre = np.argmax(np.where(w, d['before'], -np.inf))
    established = q & ~d['new_crust']
    key = d['out_key']
    hidden = d['out_cont'] & (d['out_under'] > 0)
    hw = np.einsum('ijk,ik->ij', d['Q'][np.searchsorted(d['ids'], key[hidden]//g.size)], g.xyz[key[hidden] % g.size])
    hx, hy = coords(hw)
    region = (hx >= lon-2) & (hx < lon+2) & (hy >= 5) & (hy < 40)
    return dict(stack=volume(c), flow=volume(flow), rift=volume(d['rift']),
                buried_km3=a[key[hidden][region] % g.size]@d['out_crust'][hidden][region],
                other=volume(np.where(established, d['deformed']-d['gather']-d['rift']-flow, 0.)),
                erosion=volume(d['cut']), sediment=volume(d['deposit']),
                transferred_km2=g.area[moved[q[sites]] % g.size].sum()/1e6,
                pre_peak=d['before'][w].max(), peak=d['elevation_m'][w].max(),
                pre_node=pre, post_same=d['elevation_m'][pre], pre_lat=y[pre],
                pre_cut=d['cut'][pre], pre_deposit=d['deposit'][pre],
                peak_crust=d['crust_thickness_m'][w].max(), plate=int(p[np.argmax(np.where(w, d['elevation_m'], -np.inf))]),
                peak_stack=np.maximum(c[top], 0.).max(initial=0.), belt_stack=a[top]@c[top].astype(float),
                belt_flow=a[top]@flow[top].astype(float), belt_cut=a[top]@d['cut'][top].astype(float),
                belt_sed=a[top]@d['deposit'][top].astype(float))


def profile(z, index, lon, src, t):
    x = np.arange(360)-179.5
    y = 89.5-np.arange(180)
    m = (x >= lon-2) & (x < lon+2)
    h = reduce_grid(z[index], 4) if index is not None else z
    heights = h[:, m].mean(axis=1)
    result = dict(age=t, arm=src, lon=lon)
    for k, field in [('raw', h), ('marine', marine_surface(h.ravel(), grid(180))[0].reshape(h.shape))]:
        region = (y >= 26) & (y < 36)
        a = grid(180).area.reshape(h.shape)
        result[k+'_high'] = a[region][:, m][field[region][:, m] >= 4000].sum()/1e6
        result[k+'_ridge'] = field[region][:, m].max()
        elevated = (field[:, m].mean(1) >= 3000) & (y >= 20) & (y < 40)
        bounds = np.flatnonzero(np.diff(np.r_[0, elevated, 0])).reshape(-1, 2)
        result[k+'_width_km'] = (bounds[:, 1]-bounds[:, 0]).max(initial=0)*111.195
    result.update({f'lat{int(b)}': z0 for b, z0 in zip(y, heights) if 5 <= b < 41})
    return result


def analyse(youngest):
    g = CubeSphere(217)
    index = equirect_nodes(g, 720)
    x, y = coords(g.xyz)
    rows, relief = [], []
    for t in range(84, youngest-1, -1):
        for arm in ['forced', 'network-85']+(['network-30'] if t < 30 else []):
            path = history(t) if arm == 'forced' else OUT/arm/f'{t:03}.npz'
            with np.load(path) as f:
                d = dict(f)
            v = velocities(g, d, t)
            flow = d['flow'] if 'flow' in d else np.load(OUT/f'flow/{t:03}.npy')
            for lon in LONGITUDES:
                rows.append(dict(age=t, arm=arm, lon=lon, **contact(g, v, lon), **budget(g, x, y, d, lon, flow)))
                if t in AGES:
                    relief.append(profile(d['elevation_m'], index, lon, arm, t))
        if t in AGES:
            with np.load(snapshot(ROOT/'historical', 0, t)) as f:
                free = f['elevation_m']
            earth = read_earth(t)
            for lon in LONGITUDES:
                relief.append(profile(earth, None, lon, 'Earth', t))
                relief.append(profile(free, index, lon, 'free', t))
    save(OUT/'contacts.csv', rows)
    save(OUT/'profiles.csv', relief)


if __name__ == '__main__':
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--youngest', type=int, default=0)
    analyse(parser.parse_args().youngest)
