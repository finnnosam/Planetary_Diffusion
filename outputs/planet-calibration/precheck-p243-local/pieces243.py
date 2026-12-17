"""Separate kinematic feedback from ocean coverage, outside the decision sweep."""
from concurrent.futures import ProcessPoolExecutor
from pathlib import Path
import csv
import sys
import numpy as np

from planet_grid.sphere_graph import CubeSphere
from planet_tectonics.plates import PlateSim
from planet_tectonics.contacts import LocalContacts, ContactStep


def run(arm):
    claim = arm if arm in ('nearest', 'footprint') else 'local'
    # Restore the initial experiment before the support check was added.
    if arm != 'flank':
        LocalContacts.retain = ContactStep.retain
    if arm == 'seam':
        LocalContacts.vote = lambda s, nodes, a, b, default: (np.full(len(nodes), default), 1)
        LocalContacts.retain = LocalContacts.orient = lambda *args: None
    if arm == 'front':
        LocalContacts.cover = LocalContacts.retain = lambda *args: None
    if arm == 'burial':
        LocalContacts.cover = LocalContacts.orient = lambda *args: None
        LocalContacts.upper = lambda s, nodes, a, b: np.full(len(nodes), -1, int)
    if arm in ('exposed', 'advect'):
        retain = LocalContacts.retain

        def surface(self, sim, claimed, cont, nclaim, top):
            retain(self, sim, claimed, cont, nclaim, top)
            w = np.flatnonzero((nclaim > 1) & ~(cont & claimed).any(0))
            live = claimed[:, w].copy()
            for k, pl in enumerate(sim.plates):
                j = np.flatnonzero(live[k])
                if arm == 'advect':
                    from planet_grid.fields import nearest_nodes
                    cells = nearest_nodes(sim.g, sim.g.xyz[w[j]]@self.rotations[pl.id])
                    live[k, j] = self.departure[cells] == pl.id
                else:
                    live[k, j] = pl.under[sim._claim_idx[k, w[j]]] == 0
            i = live.sum(0) == 1
            top[w[i]] = live[:, i].argmax(0)
        LocalContacts.retain = surface
    if arm == 'orient':
        LocalContacts.vote = lambda s, nodes, a, b, default: (np.full(len(nodes), default), 1)
    if arm == 'vote':
        LocalContacts.orient = lambda *args: None
    if arm in ('patch', 'consensus'):
        from planet_tectonics.graphops import components
        vote = LocalContacts.vote

        def coherent(self, nodes, a, b, default):
            v, weight = vote(self, nodes, a, b, default)
            if arm == 'patch':
                valid = np.zeros(self.g.size, bool)
                valid[nodes] = True
                labels = components(valid, self.g.nbr)[nodes]
            else:
                labels = np.zeros(len(nodes), int)
            score = np.bincount(labels, weights=np.where(v, 1., -1.))[labels]
            prefer = np.where(score == 0, default, score > 0)
            return prefer, weight
        LocalContacts.vote = coherent
    if arm == 'connected':
        retain = LocalContacts.retain

        def surface(self, sim, claimed, cont, nclaim, top):
            retain(self, sim, claimed, cont, nclaim, top)
            w = np.flatnonzero((nclaim > 1) & ~(cont & claimed).any(0))
            live = claimed[:, w].copy()
            for k, pl in enumerate(sim.plates):
                j = np.flatnonzero(live[k])
                nb = sim.g.nbr[w[j]]
                live[k, j] = ((nb>=0) & (top[nb] == k) & (nclaim[nb]>0)).sum(1) > (nb>=0).sum(1)/2
            i = live.sum(0) == 1
            top[w[i]] = live[:, i].argmax(0)
        LocalContacts.retain = surface
    g = CubeSphere(96)
    sim = PlateSim(g, seed=1059, params=dict(threads=2, claim_rule=claim))
    with Path(__file__).with_name(f'pieces-{arm}.csv').open('w', newline='') as f:
        writer = csv.writer(f)
        writer.writerow(['t','plates','detached','edge','trench','peak'])
        for k in range(251):
            if k:
                sim.step()
            state = sim.state()
            writer.writerow([sim.t, len(sim.plates), sim.detached_area()/g.area.sum(),
                             np.count_nonzero(state['boundary_type']), sim.trench.sum() if k else 0,
                             state['elevation_m'].max()])
            if k % 10 == 0:
                f.flush()
    return arm


if __name__ == '__main__':
    arms = sys.argv[1:] or ['nearest', 'footprint', 'seam', 'front', 'burial', 'local']
    with ProcessPoolExecutor(max_workers=len(arms), max_tasks_per_child=1) as pool:
        print(list(pool.map(run, arms)))
