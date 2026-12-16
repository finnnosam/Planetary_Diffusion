"""Approximate prescribed deformation with rotations of bordering rigid plates."""
import heapq

import numpy as np

from planet_grid.jit import njit


@njit(cache=True)
def _grow(slots, rigid, nodes, spins, xyz, speed, nbr, dist):
    """Expand from rigid margins, preferring the smallest worst residual along the path."""
    result = slots.copy()
    queue = [(0., 0., 0, 0)]
    queue.pop()
    for i in nodes:
        result[i] = -1
        for j in nbr[i]:
            if j >= 0 and rigid[j]:
                heapq.heappush(queue, (0., 0., int(j), int(slots[j])))
    done = np.zeros(len(slots), np.bool_)
    while queue:
        cost, length, i, k = heapq.heappop(queue)
        if done[i]:
            continue
        result[i] = k
        done[i] = True
        u, v, w = spins[k]
        for edge in range(nbr.shape[1]):
            j = nbr[i, edge]
            if j < 0 or result[j] >= 0:
                continue
            x, y, z = xyz[j]
            a, b, c = speed[j]
            err = (v*z-w*y-a)**2 + (w*x-u*z-b)**2 + (u*y-v*x-c)**2
            heapq.heappush(queue, (max(cost, err), length+dist[i, edge], int(j), k))
    return result


def propose(g, labels, rigid, ids, spins, nodes, velocity):
    """Only valid network cells may carry the frontier. Isolated cells keep nearest motion."""
    # Index by sorted slots so sparse reconstruction IDs do not size the arrays.
    slots = np.searchsorted(ids, labels)
    speed = np.zeros((g.size, 3))
    speed[nodes] = velocity
    result = _grow(slots, rigid, nodes, spins, g.xyz, speed, g.nbr, g.dist)
    proposed = result[nodes]
    return np.where(proposed >= 0, ids[proposed], labels[nodes])


def assign(g, labels, rigid, ids, omega, nodes, velocity, incumbent):
    """Apply the pass 222 half-cell rule to finite velocities at one-Myr departures."""
    if not len(nodes):
        return 0.
    spins = omega*g.radius/1e3
    candidate = propose(g, labels, rigid, ids, spins, nodes, velocity)

    def error(keys):
        return np.linalg.norm(np.cross(spins[np.searchsorted(ids, keys)], g.xyz[nodes])-velocity, axis=1)

    gain = error(labels[nodes])-error(candidate)
    margin = .5*np.sqrt(g.area[nodes])/1e3
    # Keep a proposed incumbent within numerical resolution, but never
    # retain a retired plate or choose a host outside the grown proposal.
    accept = (gain > margin) | ((incumbent[nodes] == candidate) & (gain >= -margin))
    changed = accept & (candidate != labels[nodes])
    labels[nodes[changed]] = candidate[changed]
    return float(g.area[nodes[changed]].sum()/1e6)


def incumbents(sim, hosts):
    """Read the departure motion partition before switching back to material ownership."""
    by_id = {plate.id: key for key, plate in hosts.items()}
    by_id.update(getattr(sim, 'remnants', {}))
    table = np.full(max(max(by_id, default=-1), sim.owner.max())+1, -1, dtype=np.int64)
    for i, key in by_id.items():
        table[i] = key
    active = sim.owner >= 0
    result = np.full(sim.owner.shape, -1, dtype=np.int64)
    result[active] = table[sim.owner[active]]
    return result
