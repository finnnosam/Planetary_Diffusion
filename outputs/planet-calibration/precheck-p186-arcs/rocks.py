"""Western US diagnostic using the public 2007 NAVDAT geochemical snapshot."""
import struct
from zipfile import ZipFile

import numpy as np

from planet_grid.fields import nearest_nodes
from planet_grid.paths import DATA
from planet_grid.sphere_graph import CubeSphere
from belts import OUT, ROOT
from exposure import exact, world
from forward import shift
from predict import REF
from score import matches

ARCHIVE = DATA/'NAVDAT'/'MajorElementsAsReported_11-27-2007.zip'


def records():
    """Read only the named DBF fields, without unpacking hundreds of MB to disk."""
    with ZipFile(ARCHIVE) as z, z.open('MajorElementsAsReported/MajorElementsAsReported.dbf') as stream:
        n, start, size = struct.unpack_from('<IHH', stream.read(32), 4)
        fields, offset = {}, 1
        for _ in range((start-33)//32):
            descriptor = stream.read(32)
            name = descriptor[:11].split(b'\0')[0].decode('ascii')
            fields[name] = slice(offset, offset+descriptor[16])
            offset += descriptor[16]
        assert offset == size and stream.read(1) == b'\r'
        for _ in range(n):
            row = stream.read(size)
            if row[:1] == b'*':
                continue
            age = float(row[fields['AGE']])
            if 0 < age <= 250:
                method = row[fields['TECHNIQUE']].strip().upper()
                yield (float(row[fields['LATITUDE']]), float(row[fields['LONGITUDE']]), age,
                       method in (b'K-AR', b'AR_AR') or method.startswith(b'U-PB'))


def western(lat, lon):
    return (lat >= 30) & (lat <= 49) & (lon >= -126) & (lon <= -100)


def timing(nodes, time, belt, perm):
    binned = belt.reshape(25, 10, -1).any(1)
    t, i = np.unique(np.stack((time//10, nodes), axis=1), axis=0).T
    around = binned.copy()
    around[1:] |= binned[:-1]
    around[:-1] |= binned[1:]
    print('Occupied node and 10 Myr pairs', len(i), 'same bin and +/-10 Myr, real and shifted',
          [(int(binned[t, j].sum()), int(around[t, j].sum())) for j in (i, perm[i])])


def main():
    g = CubeSphere(217)
    with np.load(ROOT/'thermal.npz') as old:
        z = old['z']
    with np.load(OUT/'events.npz') as f:
        c, belt = f['c'], f['belt']
    lat, lon = np.degrees(np.arcsin(g.xyz[:, 2])), np.degrees(np.arctan2(g.xyz[:, 1], g.xyz[:, 0]))
    region = western(lat, lon)
    ix = np.flatnonzero(c)
    perm = np.arange(len(ix))
    take = np.flatnonzero(region[c])
    perm[take] = take[shift(g.xyz[ix[take]])]
    a, b, ages, strict = np.array(list(records())).T
    keep = western(a, b)
    u, v = np.radians(a[keep]), np.radians(b[keep])
    node = nearest_nodes(g, np.stack([np.cos(u)*np.cos(v), np.cos(u)*np.sin(v), np.sin(u)], axis=1))
    valid = c[node] & region[node]
    nodes = np.searchsorted(ix, node[valid])
    ages = ages[keep][valid]
    # Place each age on its containing 1 Myr step. The reset acts at the younger end.
    time = np.ceil(ages).astype(int)-1
    metrics = dict(belt=world(c, belt.any(0)))
    reset = np.zeros_like(belt)
    reset[time, nodes] = True
    selected = strict[keep][valid].astype(bool)
    isotope = np.zeros_like(belt)
    isotope[time[selected], nodes[selected]] = True
    for key, use in [('all', np.ones(len(nodes), bool)), ('strict', strict[keep][valid].astype(bool))]:
        print(key, 'records', use.sum(), 'sites on model grid', len(np.unique(nodes[use])))
        timing(nodes[use], time[use], belt, perm)
        for suffix, cutoff in [('', 250), ('_recent', 66)]:
            sites = nodes[use & (ages <= cutoff)]
            mask = np.zeros(len(ix), bool)
            mask[sites] = True
            metrics[key+suffix] = world(c, mask)
            print(key+suffix, 'nodes', mask.sum(), 'outside all past belts', (mask & ~belt.any(0)).sum())
    with np.load(REF/'moho-independent-n217.npz') as obs:
        group = next(matches(g, dict(z=z, land=exact(), **metrics), obs, list(metrics)))[1]
    high = (group['z'] > 2250) & (group['z'] <= 2750)
    for k in metrics:
        hit = high & (group[k] > 0)
        print(k, 'matched cells', hit.sum(), 'no belt in matched nodes', (hit & (group['belt'] == 0)).sum())
    np.savez_compressed(OUT/'dated-events.npz', c=c, reset=reset, perm=perm, region=region,
                        isotope=isotope, **metrics)


if __name__ == '__main__':
    main()
