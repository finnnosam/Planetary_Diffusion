"""Optional paired replay of continental spreading for the root slope experiment (journal 226)."""
from copy import copy

import numpy as np

from planet_tectonics import crust_flow


class RootTrace:
    """Inspect the completed column-slope step. Only a private copy books the uniform replay."""

    def __init__(self):
        self.previous = self.pending = None
        self.rows = []

    def __call__(self, sim, before, after, dt):
        if sim.t < -40.-dt:
            return
        if sim.p['crust_flow_rule'] != 'rey':
            raise ValueError("The root trace requires mixed boundary conditions")
        pin = crust_flow.pinned_nodes(sim)
        owner, cont = sim.owner, sim.world['cont']
        if self.pending is not None:
            candidates, loss = self.pending
            gap = candidates & pin & cont & (owner == self.previous[1])
            self.rows[-1]['gap_loss60'] = float(loss[gap].sum())
        if sim.t >= -40.:
            replay = copy(sim)
            replay.p = dict(sim.p, flow_slope='uniform')
            replay.erosion_totals = {}
            uniform = crust_flow.flow(replay, before, dt)
            row = {'t': float(sim.t)}
            weights = sim.g.area*cont/1e15    # metres of excess thickness to million km³
            for km in (60, 65):
                initial = weights*np.maximum(before-km*1000., 0.)
                row[f'initial{km}'] = float(initial.sum())
                for name, result in (('uniform', uniform), ('column', after)):
                    loss = initial-weights*np.maximum(result-km*1000., 0.)
                    row[f'{name}{km}'] = float(loss.sum())
                    if km == 60 and name == 'column':
                        gross = np.maximum(loss, 0.)
                        row['gross60'] = float(gross.sum())
                        row['unpinned60'] = float(gross[~pin].sum())
                        if self.previous is not None:
                            prev_pin, prev_owner = self.previous
                            self.pending = (prev_pin & ~pin & cont & (prev_owner == owner), gross)
            self.rows.append(row)
        # Compare consecutive world cells only while continental and owned by the same plate.
        self.previous = (pin & cont, owner.copy())
