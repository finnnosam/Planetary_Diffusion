"""Measure the step at arc conversion on isolated columns. Journal 228."""
import json
import os
import sys
from concurrent.futures import ProcessPoolExecutor
from unittest.mock import patch
import numpy as np

from planet_tectonics import surface
from planet_tectonics.lithosphere import submerged_increment

from planet_grid.sphere_graph import CubeSphere
from planet_reviews.crust_review import run_params
from track import REF
sys.path.insert(0, os.getcwd())
from scripts.preview_surface import FrozenSurface


def batches(g, ix):
    # Greedy colouring of the conflict graph.
    xyz = g.xyz[ix]
    cutoff = 1.-.5*(600e3/g.radius)**2
    colour = np.full(ix.size, -1)
    for i, here in enumerate(xyz):
        taken = set(colour[xyz@here >= cutoff])
        colour[i] = next(k for k in range(len(taken)+1) if k not in taken)
    for c in range(colour.max()+1):
        yield np.flatnonzero(colour == c)


def read(seed, carry=False):
    g = CubeSphere(217)
    path = REF/f'seed{seed}'
    p = run_params(path)
    with np.load(path/'snapshots/t+0000.0.npz') as d:
        snap = dict(d)
    sim = FrozenSurface(g, snap, p)
    z = sim.baseline(snap, None)[0]
    w = sim.world
    cap = p['arc_to_continent_thick_m']
    nb = g.nbr
    sea = float(snap['sea_level_m'])
    cand = ~w['cont'] & (w['thick'] >= p['arc_buoyant_thick_m']) & (w['thick'] < cap)
    ix = np.flatnonzero(cand)

    flex = surface.displaced_surface

    def solve(nodes, threshold, convert, local=False, reset=True):
        def isolated(base, height, mass, rm, rw, dry, wet):
            # Only change the selected oceanic columns. The production solve
            # still sees the sediment load and the original surrounding plate.
            # Positive moves the arc load to local balance. Negative reverses
            # that operation on the continental side, retaining the load.
            extra = (cap-p['ocean_thick_m'])*(-1 if convert else 1)
            base[nodes] += submerged_increment(base[nodes], extra*(1.-p['rho_crust']/rm), p)
            height[nodes] -= extra
            mass[nodes] -= extra*p['rho_crust']
            return flex(base, height, mass, rm, rw, dry, wet)

        saved = {key: w[key][nodes].copy() for key in ('thick', 'cont', 'therm')}
        if threshold:
            w['thick'][nodes] = cap
        if convert:
            w['cont'][nodes] = True
            w['therm'][nodes] = sim.t if reset else np.nan
        with patch.object(surface, 'displaced_surface', isolated if local else flex):
            h, _, level = sim.surface()
        for key, v in saved.items():
            w[key][nodes] = v
        return h[nodes]+level-sea

    before, after = np.empty(len(ix)), np.empty(len(ix))
    local, unheated = np.empty(len(ix)), np.empty(len(ix))
    err = 0.
    for batch in batches(g, ix):
        if carry:
            before[batch] = solve(ix[batch], True, False)
            after[batch] = solve(ix[batch], True, True, local=True)
            continue
        local[batch] = solve(ix[batch], True, False, local=True)
        unheated[batch] = solve(ix[batch], True, True, reset=False)
        for dest, conv in ((before, False), (after, True)):
            dest[batch] = solve(ix[batch], True, conv)
            if seed == 1001:
                check = solve(ix[batch[:1]], True, conv)[0]
                err = max(err, abs(check-dest[batch[0]]))
    if carry:
        shift = np.abs(before-after)
        return dict(error50=np.median(shift), error95=np.percentile(shift, 95),
                    shift=np.mean(after-before), peak=after.max(), ocean_peak=before.max(),
                    drown=(after[before > 0] <= 0).mean())
    ocean = np.flatnonzero(~w['cont'] & (z > 0))
    levels = np.where(nb[ocean] >= 0, z[nb[ocean]], np.nan)
    single = ocean[(np.nanmax(levels, axis=1) <= 0) & (np.nanmedian(levels, axis=1) < -200)]
    swapped = np.empty(len(single))
    for batch in batches(g, single):
        swapped[batch] = solve(single[batch], False, True)
    return dict(flex_change=np.mean(local-before), base_change=np.mean(unheated-local),
                thermal_change=np.mean(after-unheated), total_change=np.mean(after-before),
                count=len(ix), error=err, ocean=np.median(before), converted=np.median(after),
                drop=np.median(before-after), exposed=(before > 0).mean(),
                drown=(after[before > 0] <= 0).mean(), deep_single=len(single),
                original_drop=np.median(z[single]-swapped), original_lost=(swapped <= 0).mean())


if __name__ == '__main__':
    os.environ['NUMBA_NUM_THREADS'] = '2'
    import argparse
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('output', nargs='?')
    parser.add_argument('--carry', action='store_true', help='Test retaining the flexural load at conversion')
    args = parser.parse_args()
    with ProcessPoolExecutor(2) as pool:
        rows = list(pool.map(read, range(1001, 1007), [args.carry]*6))
    if args.output:
        with open(args.output, 'x') as out:
            json.dump(rows, out, indent=2)
    for k in rows[0]:
        x = [r[k] for r in rows]
        print(f'{k:20} {np.mean(x):9.3f}', *(f'{v:9.3f}' for v in x))
