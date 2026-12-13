"""Trace the 85–75 Ma spike on the original and repaired prescribed searches."""
import sys
from pathlib import Path
from unittest.mock import patch

import numpy as np

from scripts import earth_forced as d

CENTER = 60829


class Local:
    def __init__(self, rho):
        self.rho = rho

    def deflection(self, mass):
        return mass/self.rho


def trace(root, folder):
    original = d.drive

    def drive(sim, hosts, stage, age):
        g = sim.g
        near = g.xyz@g.xyz[CENTER] > np.cos(600e3/g.radius)
        erode = sim._erode
        step = sim.step
        merge = sim.merge

        def columns(label):
            best = []
            for pl in sim.plates:
                ids = np.flatnonzero(pl.mask)
                w = sim._forward_nodes(pl)[ids]
                sub = ids[near[w]]
                if len(sub):
                    k = sub[np.argmax(pl.thick[sub]+pl.sed[sub])]
                    best.append((round(float(pl.thick[k]+pl.sed[k])), pl.id, int(k), round(float(pl.thick[k])),
                                 round(float(pl.sed[k])), int(pl.under[k])))
            print(label, max(best), end=' ')

        def welded(big, small):
            merge(big, small)
            columns(f'after {small.id}->{big.id}')

        def prior():
            columns('assigned')
            step()

        def inspect(th):
            w = sim.world
            z = sim.elevation(th)
            i = int(np.where(near, z, -np.inf).argmax())
            dry = Local(sim.p['rho_mantle'])
            wet = Local(sim.p['rho_mantle']-sim.p['rho_water'])
            with patch.object(sim, 'flex_dry', dry), patch.object(sim, 'flex_wet', wet):
                local = sim.elevation(th)
            no_sed = sim.elevation(th, np.zeros_like(w['sed']))
            read = []
            for k, (ws, cs, wt) in sim._tent.items():
                pl = sim.plates[k]
                for r in np.flatnonzero(ws == i):
                    for j in np.unique(cs[r]):
                        weight = wt[r, cs[r] == j].sum()
                        if weight > 0:
                            read.append((pl.id, int(j), round(float(weight), 3),
                                         round(float(pl.thick[j])), round(float(pl.sed[j]))))
            print('node', i, 'inputs', read, 'world, before erosion, sed, z, local z, bare z',
                  *np.round([w['thick'][i], th[i], w['sed'][i], z[i], local[i], no_sed[i]]).astype(int), end=' ')
            result = erode(th)
            np.testing.assert_allclose(sim.z_last, z, rtol=0, atol=1e-6)
            print('cut', round(result[0][i]), end=' ')
            return result

        print('arrival', age-1, end=' ')
        columns('initial')
        with patch.object(sim, 'merge', welded), patch.object(sim, 'step', prior), patch.object(sim, '_erode', inspect):
            result = original(sim, hosts, stage, age)
        columns('return')
        print(flush=True)
        return result

    with patch.object(d, 'drive', drive):
        d.verify(root, folder, 85, 75)


if __name__ == '__main__':
    trace(Path(sys.argv[1]), sys.argv[2])
